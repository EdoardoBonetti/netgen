#include <mystdlib.h>
#include <algorithm>
#include "meshing.hpp"

namespace netgen
{
  using ngcore::ParallelForRange;
  using ngcore::ParallelFor;
  using ngcore::TasksPerThread;

  /*
  template <class T>
  void QuickSortRec (FlatArray<T> data,
                     int left, int right)
  {
    int i = left;
    int j = right;
    T midval = data[(left+right)/2];
  
    do
      {
        while (data[i] < midval) i++;
        while (midval < data[j]) j--;
      
        if (i <= j)
          {
            Swap (data[i], data[j]);
            i++; j--;
          }
      }
    while (i <= j);
    if (left < j) QuickSortRec (data, left, j);
    if (i < right) QuickSortRec (data, i, right);
  }

  template <class T>
  void QuickSort (FlatArray<T> data)
  {
    if (data.Size() > 1)
      QuickSortRec (data, 0, data.Size()-1);
  }
  */



  
  MeshTopology ::  MeshTopology (const Mesh & amesh)
    : mesh(&amesh)
  {
    buildedges = static_buildedges;
    buildfaces = static_buildfaces;
    buildvertex2element = static_buildvertex2element;
    timestamp = -1;
  }

  MeshTopology :: ~MeshTopology () { ;  }

  bool MeshTopology :: NeedsUpdate() const
  { return (timestamp <= mesh->GetTimeStamp()); }

  bool MeshTopology :: MatchesElements () const
  {
    size_t ne = mesh->GetNE(), nse = mesh->GetNSE(), nseg = mesh->GetNSeg();
    if (buildedges && (edges.Size() != ne || surfedges.Size() != nse || segedges.Size() != nseg))
      return false;
    if (buildfaces && (faces.Size() != ne || surffaces.Size() != nse))
      return false;
    return true;
  }

  bool MeshTopology :: HasCanonicalNumbering () const
  {
    for (size_t i = 1; i < edge2vert.Size(); i++)
      if (!(edge2vert[EdgeIndex::FromNr0(i-1)] < edge2vert[EdgeIndex::FromNr0(i)]))
        return false;
    for (size_t i = 1; i < face2vert.Size(); i++)
      if (!(face2vert[FaceIndex::FromNr0(i-1)] < face2vert[FaceIndex::FromNr0(i)]))
        return false;

    auto mark = [](auto & used, auto nr) { if (nr.IsValid()) used.SetBit(nr); };
    if (buildedges)
      {
        TBitArray<EdgeIndex> used(edge2vert.Size());
        used.Clear();
        for (ElementIndex ei : mesh->VolumeElements().Range())
          for (EdgeIndex e : GetEdges(ei))
            mark(used, e);
        for (SurfaceElementIndex sei : mesh->SurfaceElements().Range())
          for (EdgeIndex e : GetEdges(sei))
            mark(used, e);
        for (SegmentIndex si : mesh->LineSegments().Range())
          mark(used, segedges[si]);
        if (used.NumSet() != edge2vert.Size())
          return false;
      }
    if (buildfaces)
      {
        TBitArray<FaceIndex> used(face2vert.Size());
        used.Clear();
        for (ElementIndex ei : mesh->VolumeElements().Range())
          for (FaceIndex f : GetFaces(ei))
            mark(used, f);
        for (SurfaceElementIndex sei : mesh->SurfaceElements().Range())
          mark(used, surffaces[sei]);
        if (used.NumSet() != face2vert.Size())
          return false;
      }
    return true;
  }


  void MeshTopology :: DoArchive (Archive & ar)
  {
    bool canonical = true;
    if (ar.Output())
      {
        if (NeedsUpdate())
          Update();
        canonical = HasCanonicalNumbering();
      }
    ar & canonical;
    if (canonical) return;

    Array<int> e2v, f2v;
    if (ar.Output())
      {
        for (auto & e : edge2vert)
          for (auto pi : e)
            e2v.Append (pi.Nr1());
        for (auto & f : face2vert)
          for (auto pi : f)
            f2v.Append (pi.IsValid() ? pi.Nr1() : 0);
      }
    ar & e2v & f2v;
    if (ar.Input())
      {
        Array<std::array<PointIndex,2>, EdgeIndex> edges(e2v.Size()/2);
        for (auto i : Range(edges))
          for (int j = 0; j < 2; j++)
            edges[i][j] = PointIndex::FromNr1(e2v[2*i.Nr0()+j]);
        Array<std::array<PointIndex,4>, FaceIndex> faces(f2v.Size()/4);
        for (auto i : Range(faces))
          for (int j = 0; j < 4; j++)
            {
              int pn = f2v[4*i.Nr0()+j];
              faces[i][j] = pn > 0 ? PointIndex::FromNr1(pn) : PointIndex(PointIndex::INVALID);
            }
        SetNumbering (std::move(edges), std::move(faces));
      }
  }

  void MeshTopology :: EnableTable (string name, bool set)
  {
    if (name == "edges")
      SetBuildEdges(set);
    else if (name == "faces")
      SetBuildFaces(set);
    else if (name == "parentedges")
      SetBuildParentEdges(set);
    else if (name == "parentfaces")
      SetBuildParentFaces(set);
    else
      throw Exception ("nothing known about table "+name +"\n"
                       "known are 'edges', 'faces', 'parentedges', 'parentfaces'");
  }

  bool MeshTopology :: static_buildedges = true; 
  bool MeshTopology :: static_buildfaces = true; 
  bool MeshTopology :: static_buildvertex2element = true; 
  
  void MeshTopology :: EnableTableStatic (string name, bool set)
  {
    if (name == "edges")
      static_buildedges = set;
    else if (name == "faces")
      static_buildfaces = set;      
    else if (name == "vertex2element")
      static_buildvertex2element = set;      
    else
      throw Exception ("nothing known about table "+name +"\n"
                       "known are 'edges', 'faces', 'vertex2element'");
  }

  
  template <typename FUNC>
  void LoopOverEdges (const Mesh & mesh, MeshTopology & top, PointIndex v,
                      FUNC func)
  {
    for (ElementIndex elnr : top.GetVertexElements(v))
      {
        auto el = mesh[elnr];

        auto eledges = MeshTopology::GetEdges (el.GetType());
        for (int k = 0; k < eledges.Size(); k++)
          {
            PointIndices<2> edge(el[eledges[k][0]], el[eledges[k][1]]);

            bool edgedir = edge[0] > edge[1];
            if (edgedir) swap (edge[0], edge[1]);
            if (edge[0] != v) continue;

            func (edge, elnr, k, 3);
          }      
      }
    
    for (SurfaceElementIndex elnr : top.GetVertexSurfaceElements(v))
      {
        const Element2dRef & el = mesh[elnr];

        auto eledges = MeshTopology::GetEdges (el.GetType());
        for (int k = 0; k < eledges.Size(); k++)
          {
            PointIndices<2> edge(el[eledges[k][0]], el[eledges[k][1]]);

            int edgedir = (edge[0] > edge[1]);
            if (edgedir) swap (edge[0], edge[1]);
            
            if (edge[0] != v) continue;

            func (edge, elnr, k, 2);
          }        
      }
    
    for (SegmentIndex elnr : top.GetVertexSegments(v))
      {
        const Segment & el = mesh[elnr];
        PointIndices<2> edge(el[0], el[1]);
        int edgedir = (edge[0] > edge[1]);
        if (edgedir) swap (edge[0], edge[1]);
        
        edge.Sort();
        if (edge[0] != v) continue;
        
        func (edge, elnr, 0, 1);
      }
  }
  
  template <typename FUNC>
  void LoopOverFaces (const Mesh & mesh, MeshTopology & top, PointIndex v,
                      FUNC func)
  {
    for (ElementIndex elnr : top.GetVertexElements(v))
      {
        auto el = mesh[elnr];
        
        int nelfaces = MeshTopology::GetNFaces (el.GetType());
        auto elfaces = MeshTopology::GetFaces (el.GetType());
        
        for (int j = 0; j < nelfaces; j++)
          if (elfaces[j][3] < 0)
            
            { // triangle
              PointIndices<4> face(el[elfaces[j][0]], el[elfaces[j][1]], 
                                   el[elfaces[j][2]], PointIndex(PointIndex::INVALID));


              [[maybe_unused]] int facedir = 0;
              if (face[0] > face[1])
                { swap (face[0], face[1]); facedir += 1; }
              if (face[1] > face[2])
                { swap (face[1], face[2]); facedir += 2; }
              if (face[0] > face[1])
                { swap (face[0], face[1]); facedir += 4; }

              if (face[0] != v) continue;

              func (face, elnr, j, true);
            }
        /*
              if (pass == 1)
                {
                  if (!vert2face.Used (face))
                    {
                      nfa++;
                      vert2face.Set (face, nfa);
                      IVec<4> hface(face[0],face[1],face[2],0);
                      face2vert.Append (hface);
                    }
                }
              else
                {
                  int facenum = vert2face.Get(face);
                  faces[elnr][j].fnr = facenum-1;
                  faces[elnr][j].forient = facedir;
                }
        */
          else
            {
              // quad
              // int facenum;
              PointIndices<4> face4(el[elfaces[j][0]], el[elfaces[j][1]],
                                    el[elfaces[j][2]], el[elfaces[j][3]]);
              
              // int facedir = 0;
              if (min2 (face4[0], face4[1]) > 
                  min2 (face4[3], face4[2])) 
                {  // z - flip
                  // facedir += 1; 
                  swap (face4[0], face4[3]);
                  swap (face4[1], face4[2]);
                }
              if (min2 (face4[0], face4[3]) >
                  min2 (face4[1], face4[2])) 
                {  // x - flip
                  // facedir += 2; 
                  swap (face4[0], face4[1]);
                  swap (face4[2], face4[3]);
                }
              if (face4[1] > face4[3])
                {  // diagonal flip
                  // facedir += 4; 
                  swap (face4[1], face4[3]);
                }
              
              if (face4[0] != v) continue;
              
              func(face4, elnr, j, true);
                /*
              IVec<3> face(face4[0], face4[1], face4[2]);
              
              
              if (vert2face.Used (face))
                {
                  facenum = vert2face.Get(face);
                }
              else
                {
                  if (pass == 2) cout << "hier in pass 2" << endl;
                  nfa++;
                  vert2face.Set (face, nfa);
                  facenum = nfa;
                  
                  IVec<4> hface(face4[0],face4[1],face4[2],face4[3]);
                  face2vert.Append (hface);
                }
              
              faces[elnr][j].fnr = facenum-1;
                          faces[elnr][j].forient = facedir;
                        }
                */
                }
      }

    
    for (SurfaceElementIndex elnr : top.GetVertexSurfaceElements(v))          
      {
        const Element2dRef & el = mesh[elnr];
        
        auto elfaces = MeshTopology::GetFaces (el.GetType());
        
        if (elfaces[0][3] < 0)
          
          { // triangle
            
            // int facenum;
            // int facedir;
            
            PointIndices<4> face(el.PNum(elfaces[0][0]+1),
                                 el.PNum(elfaces[0][1]+1),
                                 el.PNum(elfaces[0][2]+1), PointIndex(PointIndex::INVALID));
            
            // facedir = 0;
            if (face[0] > face[1])
              {
                swap (face[0], face[1]);
                // facedir += 1;
              }
            if (face[1] > face[2])
              {
                swap (face[1], face[2]);
                // facedir += 2;
              }
            if (face[0] > face[1])
              {
                swap (face[0], face[1]);
                // facedir += 4;
              }
            
            if (face[0] != v) continue;
            
            func(face, elnr, 0, false);
            /*
              if (vert2face.Used (face))
              facenum = vert2face.Get(face);
              else
              {
              nfa++;
              vert2face.Set (face, nfa);
              facenum = nfa;
              
              IVec<4> hface(face[0],face[1],face[2],0);
              face2vert.Append (hface);
              }
                
              surffaces[elnr].fnr = facenum-1;
              surffaces[elnr].forient = facedir;
            */
          }
        
        else
          
          {
            // quad
            // int facenum;
            // int facedir;
            
            PointIndices<4> face4(el.PNum(elfaces[0][0]+1),
                                  el.PNum(elfaces[0][1]+1),
                                  el.PNum(elfaces[0][2]+1),
                                  el.PNum(elfaces[0][3]+1));
            
            // facedir = 0;
            if (min2 (face4[0], face4[1]) > 
                min2 (face4[3], face4[2])) 
              {  // z - orientation
                // facedir += 1; 
                swap (face4[0], face4[3]);
                swap (face4[1], face4[2]);
              }
            if (min2 (face4[0], face4[3]) >
                min2 (face4[1], face4[2])) 
              {  // x - orientation
                // facedir += 2; 
                swap (face4[0], face4[1]);
                swap (face4[2], face4[3]);
              }
            if (face4[1] > face4[3])
              { 
                // facedir += 4; 
                swap (face4[1], face4[3]);
              }
            
            if (face4[0] != v) continue;
            func(face4, elnr, 0, false);
            /*
              IVec<3> face(face4[0], face4[1], face4[2]);
                
              if (vert2face.Used (face))
              facenum = vert2face.Get(face);
              else
              {
              nfa++;
              vert2face.Set (face, nfa);
              facenum = nfa;
                    
              IVec<4> hface(face4[0],face4[1],face4[2],face4[3]);
              face2vert.Append (hface);
              }
                
              surffaces[elnr].fnr = facenum-1;
              surffaces[elnr].forient = facedir;
              }
            */
          }
            
      }
  }
  
  
  size_t MeshTopology :: num_local_updates = 0;
  size_t MeshTopology :: num_full_updates = 0;

  bool MeshTopology :: LocalUpdatePossible () const
  {
    if (!buildvertex2element || build_parent_edges || build_parent_faces) return false;
    if (mesh->GetCommunicator().Size() > 1) return false;
    if (timestamp <= mesh->GetTimeStamp()) return false;     // not up to date with the mesh
    if (!MatchesElements()) return false;
    size_t np = mesh->GetNP();
    if (vert2element.Size() != np || vert2surfelement.Size() != np ||
        vert2segment.Size() != np || vert2pointelement.Size() != np)
      return false;
    if (buildedges && edges.Width() < 6) return false;
    if (buildfaces && faces.Width() < 4) return false;
    return true;
  }

  void MeshTopology :: BuildMaxVertTables ()
  {
    static Timer t("Topology::BuildMaxVertTables"); RegionTimer reg(t);
    size_t np = mesh->GetNP();
    maxvert2edge = ngcore::CreateTable<EdgeKey, PointIndex>
      (edge2vert.Range(), [&](auto & table, EdgeIndex e)
       { table.Add (edge2vert[e][1], EdgeKey{ edge2vert[e][0], e }); }, np);
    maxvert2face = ngcore::CreateTable<FaceKey, PointIndex>
      (face2vert.Range(), [&](auto & table, FaceIndex f)
       {
         auto & fv = face2vert[f];
         if (!fv[3].IsValid())       // triangles only: the local update looks up nothing else
           table.Add (fv[2], FaceKey{ fv[0], fv[1], f });
       }, np);
    maxvert_tables_valid = true;
  }

  /*
    The local update after a bisection. The full update keeps the numbers of all old edges and faces and appends the
    new ones sorted by their vertices; the rows of the vertex tables are sorted by element number. This does the same,
    touching only the changed and new elements: the result equals the full update.
  */
  bool MeshTopology :: UpdateLocal ()
  {
    static Timer t("Topology::UpdateLocal"); RegionTimer reg(t);
    static Timer t_tables("Topology::UpdateLocal vertex tables");
    static Timer t_edges("Topology::UpdateLocal edges");
    static Timer t_faces("Topology::UpdateLocal faces");
    auto & lc = pending;
    const Mesh & m = *mesh;
    size_t ne = m.GetNE(), nse = m.GetNSE(), nseg = m.GetNSeg(), np = m.GetNP();

    // the tables must describe the old mesh, and everything changed must be tets, trigs and segments
    if (!buildvertex2element || build_parent_edges || build_parent_faces) return false;
    if (vert2element.Size() != lc.np_old || vert2surfelement.Size() != lc.np_old ||
        vert2segment.Size() != lc.np_old || vert2pointelement.Size() != lc.np_old)
      return false;
    if (buildedges && (edges.Size() != lc.ne_old || surfedges.Size() != lc.nse_old || segedges.Size() != lc.nseg_old))
      return false;
    if (buildfaces && (faces.Size() != lc.ne_old || surffaces.Size() != lc.nse_old))
      return false;
    if (ne < lc.ne_old || nse < lc.nse_old || nseg < lc.nseg_old || np < lc.np_old) return false;
    for (auto ei : lc.vol) if (m[ei].GetType() != TET) return false;
    for (size_t i = lc.ne_old; i < ne; i++) if (m[ElementIndex::FromNr0(i)].GetType() != TET) return false;
    for (auto sei : lc.surf) if (m[sei].GetType() != TRIG) return false;
    for (size_t i = lc.nse_old; i < nse; i++) if (m[SurfaceElementIndex::FromNr0(i)].GetType() != TRIG) return false;

    T_Range<ElementIndex> newvol(ElementIndex::FromNr0(lc.ne_old), ElementIndex::FromNr0(ne));
    T_Range<SurfaceElementIndex> newsurf(SurfaceElementIndex::FromNr0(lc.nse_old), SurfaceElementIndex::FromNr0(nse));
    T_Range<SegmentIndex> newseg(SegmentIndex::FromNr0(lc.nseg_old), SegmentIndex::FromNr0(nseg));

    // ********** vertex to element tables (rows sorted by element number)
    t_tables.Start();
    vert2element.SetMinSize (np);
    vert2surfelement.SetMinSize (np);
    vert2segment.SetMinSize (np);
    vert2pointelement.SetMinSize (np);
    auto contains = [](auto & arr, PointIndex p) { for (auto q : arr) if (q == p) return true; return false; };
    for (size_t k = 0; k < lc.vol.Size(); k++)
      {
        ElementIndex ei = lc.vol[k];
        auto & old = lc.vol_old[k];
        std::array<PointIndex,4> nw;
        for (int j = 0; j < 4; j++) nw[j] = m[ei][j];
        for (auto p : old) if (!contains(nw, p)) vert2element.Remove (p, ei);
        for (auto p : nw) if (!contains(old, p)) vert2element.AddSorted (p, ei);
      }
    for (ElementIndex ei : newvol)
      for (int j = 0; j < 4; j++)
        vert2element.AddSorted (m[ei][j], ei);
    for (size_t k = 0; k < lc.surf.Size(); k++)
      {
        SurfaceElementIndex sei = lc.surf[k];
        auto & old = lc.surf_old[k];
        std::array<PointIndex,3> nw;
        for (int j = 0; j < 3; j++) nw[j] = m[sei][j];
        for (auto p : old) if (!contains(nw, p)) vert2surfelement.Remove (p, sei);
        for (auto p : nw) if (!contains(old, p)) vert2surfelement.AddSorted (p, sei);
      }
    for (SurfaceElementIndex sei : newsurf)
      for (int j = 0; j < 3; j++)
        vert2surfelement.AddSorted (m[sei][j], sei);
    for (size_t k = 0; k < lc.seg.Size(); k++)
      {
        SegmentIndex si = lc.seg[k];
        auto & old = lc.seg_old[k];
        std::array<PointIndex,2> nw { m[si][0], m[si][1] };
        for (auto p : old) if (!contains(nw, p)) vert2segment.Remove (p, si);
        for (auto p : nw) if (!contains(old, p)) vert2segment.AddSorted (p, si);
      }
    for (SegmentIndex si : newseg)
      for (int j = 0; j < 2; j++)
        vert2segment.AddSorted (m[si][j], si);
    t_tables.Stop();

    if ((buildedges || buildfaces) && !maxvert_tables_valid)
      BuildMaxVertTables();
    maxvert2edge.SetMinSize (np);
    maxvert2face.SetMinSize (np);

    // ********** edges
    if (buildedges)
      {
        RegionTimer reg(t_edges);
        auto find_edge = [&](PointIndex a, PointIndex b)   // a < b
          {
            for (auto & k : maxvert2edge[b])
              if (k.v0 == a) return k.e;
            return EdgeIndex(EdgeIndex::INVALID);
          };

        // the old edge numbers of changed segments, before they are overwritten
        Array<EdgeIndex> oldsegedges(lc.seg.Size());
        for (size_t k = 0; k < lc.seg.Size(); k++)
          oldsegedges[k] = segedges[lc.seg[k]];

        // the changed and new elements, with their edges looked up once (in parallel: the old tables are read only)
        Array<ElementIndex> vols;
        vols.Append (lc.vol);
        for (auto ei : newvol) vols.Append (ei);
        Array<SurfaceElementIndex> surfs;
        surfs.Append (lc.surf);
        for (auto sei : newsurf) surfs.Append (sei);
        auto tetedges = GetEdges (TET);
        auto trigedges = GetEdges (TRIG);
        Array<EdgeIndex> voledges(6*vols.Size()), surfedges_loc(3*surfs.Size());
        Array<PointIndices<2>> volkeys(6*vols.Size()), surfkeys(3*surfs.Size());
        auto lookup = [&](PointIndex a, PointIndex b, PointIndices<2> & key, EdgeIndex & e)
          {
            if (a > b) std::swap (a, b);
            key = PointIndices<2>(a, b);
            e = find_edge (a, b);
          };
        ParallelForRange (vols.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto el = m[vols[i]];
                for (int k = 0; k < 6; k++)
                  lookup (el[tetedges[k][0]], el[tetedges[k][1]], volkeys[6*i+k], voledges[6*i+k]);
              }
          });
        ParallelForRange (surfs.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto el = m[surfs[i]];
                for (int k = 0; k < 3; k++)
                  lookup (el[trigedges[k][0]], el[trigedges[k][1]], surfkeys[3*i+k], surfedges_loc[3*i+k]);
              }
          });

        // collect the new edges
        Array<PointIndices<2>> newedges;
        ngcore::ClosedHashTable<PointIndices<2>, int> newht(16 + 4*(vols.Size()+surfs.Size()));
        auto addnew = [&](PointIndices<2> key)
          {
            size_t pos;
            if (newht.PositionCreate (key, pos))
              {
                newht.SetData (pos, key, int(newedges.Size()));
                newedges.Append (key);
              }
          };
        auto check = [&](PointIndex a, PointIndex b)
          {
            if (a > b) std::swap (a, b);
            if (!find_edge (a, b).IsValid()) addnew (PointIndices<2>(a, b));
          };
        for (size_t i = 0; i < voledges.Size(); i++)
          if (!voledges[i].IsValid()) addnew (volkeys[i]);
        for (size_t i = 0; i < surfedges_loc.Size(); i++)
          if (!surfedges_loc[i].IsValid()) addnew (surfkeys[i]);
        for (auto si : lc.seg) check (m[si][0], m[si][1]);
        for (auto si : newseg) check (m[si][0], m[si][1]);
        // the edges between the parents of new points, as the full update ensures them: an edge cut in a later
        // round of the same bisection may belong to no element before or after it
        for (size_t i = lc.np_old; i < np && i < m.mlbetweennodes.Size(); i++)
          {
            auto pa = m.mlbetweennodes[PointIndex::FromNr0(i)];
            if (pa[0].IsValid() && pa[1].IsValid())
              check (pa[0], pa[1]);
          }

        // numbered after the old ones, sorted by vertices (as the full update does)
        struct SortEdge { int v0, v1, i; };
        std::vector<SortEdge> sorted(newedges.Size());
        for (size_t i = 0; i < newedges.Size(); i++)
          sorted[i] = { newedges[i][0].Nr0(), newedges[i][1].Nr0(), int(i) };
        std::sort (sorted.begin(), sorted.end(), [](const SortEdge & a, const SortEdge & b)
                   { return a.v0 < b.v0 || (a.v0 == b.v0 && a.v1 < b.v1); });
        Array<int> rank(newedges.Size());
        size_t ned_old = edge2vert.Size();
        edge2vert.SetSize (ned_old + newedges.Size());
        edge2segment.SetSize (ned_old + newedges.Size());
        for (size_t i = 0; i < sorted.size(); i++)
          {
            rank[sorted[i].i] = i;
            auto & key = newedges[sorted[i].i];
            EdgeIndex e = EdgeIndex::FromNr0(ned_old+i);
            edge2vert[e] = { key[0], key[1] };
            edge2segment[e] = SegmentIndex::INVALID;
            maxvert2edge.Add (key[1], EdgeKey{ key[0], e });
          }
        auto number = [&](EdgeIndex e, PointIndices<2> key)
          {
            return e.IsValid() ? e : EdgeIndex::FromNr0(ned_old + rank[newht.Get(key)]);
          };

        // element edge numbers
        edges.SetSize (ne);
        surfedges.SetSize (nse);
        segedges.SetSize (nseg);
        ParallelForRange (vols.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto row = edges[vols[i]];
                for (size_t k = 0; k < row.Size(); k++)
                  row[k] = EdgeIndex::INVALID;
                for (int k = 0; k < 6; k++)
                  row[k] = number (voledges[6*i+k], volkeys[6*i+k]);
              }
          });
        ParallelForRange (surfs.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto row = surfedges[surfs[i]];
                for (size_t k = 0; k < row.Size(); k++)
                  row[k] = EdgeIndex::INVALID;
                for (int k = 0; k < 3; k++)
                  row[k] = number (surfedges_loc[3*i+k], surfkeys[3*i+k]);
              }
          });

        // segment edges and edge2segment: the last segment of an edge wins, as in the full update
        auto segedge = [&](SegmentIndex si)
          {
            PointIndex a = m[si][0], b = m[si][1];
            if (a > b) std::swap (a, b);
            return find_edge (a, b);
          };
        for (size_t k = 0; k < lc.seg.Size(); k++)
          {
            EdgeIndex eo = oldsegedges[k];
            if (eo.IsValid() && edge2segment[eo] == lc.seg[k])
              {
                edge2segment[eo] = SegmentIndex::INVALID;
                for (SegmentIndex sj : vert2segment[edge2vert[eo][0]])
                  if (segedge(sj) == eo && (!edge2segment[eo].IsValid() || sj > edge2segment[eo]))
                    edge2segment[eo] = sj;
              }
          }
        auto setseg = [&](SegmentIndex si)
          {
            EdgeIndex e = segedge (si);
            segedges[si] = e;
            if (!edge2segment[e].IsValid() || si > edge2segment[e])
              edge2segment[e] = si;
          };
        for (auto si : lc.seg) setseg (si);
        for (auto si : newseg) setseg (si);
      }

    // ********** faces
    if (buildfaces)
      {
        RegionTimer reg(t_faces);
        auto find_face = [&](PointIndex a, PointIndex b, PointIndex c)   // a < b < c
          {
            for (auto & k : maxvert2face[c])
              if (k.v0 == a && k.v1 == b) return k.f;
            return FaceIndex(FaceIndex::INVALID);
          };
        auto sort3 = [](PointIndex & a, PointIndex & b, PointIndex & c)
          {
            if (a > b) std::swap (a, b);
            if (b > c) std::swap (b, c);
            if (a > b) std::swap (a, b);
          };
        auto tetfaces = GetFaces (TET);

        // surface elements whose volume neighbours may have changed: those at the old faces of changed slots
        Array<SurfaceElementIndex> s2v_todo;
        for (auto ei : lc.vol)
          for (int j = 0; j < 4; j++)
            {
              FaceIndex fo = faces[ei][j];
              if (fo.IsValid() && face2surfel[fo].IsValid())
                s2v_todo.Append (face2surfel[fo]);
            }
        Array<FaceIndex> oldsurffaces(lc.surf.Size());
        for (size_t k = 0; k < lc.surf.Size(); k++)
          oldsurffaces[k] = surffaces[lc.surf[k]];

        // the changed and new elements, with their faces looked up once (in parallel)
        Array<ElementIndex> vols;
        vols.Append (lc.vol);
        for (auto ei : newvol) vols.Append (ei);
        Array<SurfaceElementIndex> surfs;
        surfs.Append (lc.surf);
        for (auto sei : newsurf) surfs.Append (sei);
        Array<FaceIndex> volfaces(4*vols.Size()), surffaces_loc(surfs.Size());
        Array<PointIndices<3>> volkeys(4*vols.Size()), surfkeys(surfs.Size());
        auto lookup = [&](PointIndex a, PointIndex b, PointIndex c, PointIndices<3> & key, FaceIndex & f)
          {
            sort3 (a, b, c);
            key = PointIndices<3>(a, b, c);
            f = find_face (a, b, c);
          };
        ParallelForRange (vols.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto el = m[vols[i]];
                for (int j = 0; j < 4; j++)
                  lookup (el[tetfaces[j][0]], el[tetfaces[j][1]], el[tetfaces[j][2]], volkeys[4*i+j], volfaces[4*i+j]);
              }
          });
        for (size_t i = 0; i < surfs.Size(); i++)
          lookup (m[surfs[i]][0], m[surfs[i]][1], m[surfs[i]][2], surfkeys[i], surffaces_loc[i]);

        // collect the new faces
        Array<PointIndices<3>> newfaces;
        ngcore::ClosedHashTable<PointIndices<3>, int> newht(16 + 4*(vols.Size()+surfs.Size()));
        auto addnew = [&](PointIndices<3> key)
          {
            size_t pos;
            if (newht.PositionCreate (key, pos))
              {
                newht.SetData (pos, key, int(newfaces.Size()));
                newfaces.Append (key);
              }
          };
        for (size_t i = 0; i < volfaces.Size(); i++)
          if (!volfaces[i].IsValid()) addnew (volkeys[i]);
        for (size_t i = 0; i < surffaces_loc.Size(); i++)
          if (!surffaces_loc[i].IsValid()) addnew (surfkeys[i]);

        struct SortFace { int v0, v1, v2, i; };
        std::vector<SortFace> sorted(newfaces.Size());
        for (size_t i = 0; i < newfaces.Size(); i++)
          sorted[i] = { newfaces[i][0].Nr0(), newfaces[i][1].Nr0(), newfaces[i][2].Nr0(), int(i) };
        std::sort (sorted.begin(), sorted.end(), [](const SortFace & a, const SortFace & b)
                   { return a.v0 < b.v0 || (a.v0 == b.v0 && (a.v1 < b.v1 || (a.v1 == b.v1 && a.v2 < b.v2))); });
        Array<int> rank(newfaces.Size());
        size_t nfa_old = face2vert.Size();
        size_t nfa = nfa_old + newfaces.Size();
        face2vert.SetSize (nfa);
        face2surfel.SetSize (nfa);
        for (size_t i = 0; i < sorted.size(); i++)
          {
            rank[sorted[i].i] = i;
            auto & key = newfaces[sorted[i].i];
            FaceIndex f = FaceIndex::FromNr0(nfa_old+i);
            face2vert[f] = { key[0], key[1], key[2], PointIndex(PointIndex::INVALID) };
            face2surfel[f] = SurfaceElementIndex::INVALID;
            maxvert2face.Add (key[2], FaceKey{ key[0], key[1], f });
          }
        auto number = [&](FaceIndex f, PointIndices<3> key)
          {
            return f.IsValid() ? f : FaceIndex::FromNr0(nfa_old + rank[newht.Get(key)]);
          };

        // element face numbers
        faces.SetSize (ne);
        surffaces.SetSize (nse);
        ParallelForRange (vols.Size(), [&](auto r)
          {
            for (auto i : r)
              {
                auto row = faces[vols[i]];
                for (size_t k = 0; k < row.Size(); k++)
                  row[k] = FaceIndex::INVALID;
                for (int j = 0; j < 4; j++)
                  row[j] = number (volfaces[4*i+j], volkeys[4*i+j]);
              }
          });
        for (size_t i = 0; i < surfs.Size(); i++)
          surffaces[surfs[i]] = number (surffaces_loc[i], surfkeys[i]);

        // face2surfel: the last surface element of a face wins, as in the full update
        for (size_t k = 0; k < lc.surf.Size(); k++)
          {
            FaceIndex fo = oldsurffaces[k];
            if (fo.IsValid() && face2surfel[fo] == lc.surf[k])
              {
                face2surfel[fo] = SurfaceElementIndex::INVALID;
                for (SurfaceElementIndex sj : vert2surfelement[face2vert[fo][0]])
                  if (surffaces[sj] == fo && (!face2surfel[fo].IsValid() || sj > face2surfel[fo]))
                    face2surfel[fo] = sj;
              }
          }
        auto setf2s = [&](SurfaceElementIndex sei)
          {
            FaceIndex f = surffaces[sei];
            if (!face2surfel[f].IsValid() || sei > face2surfel[f])
              face2surfel[f] = sei;
          };
        for (auto sei : lc.surf) setf2s (sei);
        for (auto sei : newsurf) setf2s (sei);

        // surf2volelement of the surface elements next to a changed element
        surf2volelement.SetSize (nse);
        for (auto sei : lc.surf) s2v_todo.Append (sei);
        for (auto sei : newsurf) s2v_todo.Append (sei);
        auto collect = [&](ElementIndex ei)
          {
            for (FaceIndex f : faces[ei])
              if (f.IsValid() && face2surfel[f].IsValid())
                s2v_todo.Append (face2surfel[f]);
          };
        for (auto ei : lc.vol) collect (ei);
        for (auto ei : newvol) collect (ei);
        QuickSort (s2v_todo);
        size_t nmore_than_two = 0;
        for (size_t i = 0; i < s2v_todo.Size(); i++)
          {
            if (i > 0 && s2v_todo[i] == s2v_todo[i-1]) continue;
            SurfaceElementIndex sei = s2v_todo[i];
            FaceIndex f = surffaces[sei];
            IVec<2,ElementIndex> s2v(ElementIndex::INVALID, ElementIndex::INVALID);
            int cnt = 0;
            for (ElementIndex ei : vert2element[face2vert[f][0]])
              for (FaceIndex fe : faces[ei])
                if (fe == f)
                  {
                    if (cnt < 2) s2v[cnt] = ei;
                    cnt++;
                  }
            if (cnt > 2) nmore_than_two++;
            if (s2v[1].IsValid() && s2v[1] > s2v[0]) swap (s2v[0], s2v[1]);
            surf2volelement[sei] = s2v;
          }
        if (nmore_than_two > 0)
          PrintWarning ("Topology: ", nmore_than_two, " surface elements have more than two volume elements, the others are dropped");
      }
    return true;
  }


  void MeshTopology :: Update ()
  {
    static Timer timer("Topology::Update");
    static Timer timer_tables("Build vertex to element table");
    RegionTimer reg (timer);

    auto id = this->mesh->GetCommunicator().Rank();
    auto ntasks = this->mesh->GetCommunicator().Size();
  
    if (timestamp > mesh->GetTimeStamp()) return;

    if (pending.valid)
      {
        bool ok = UpdateLocal();
        pending = LocalChange();
        if (ok)
          {
            num_local_updates++;
            timestamp = NextTimeStamp();
            return;
          }
      }
    num_full_updates++;
    maxvert_tables_valid = false;

    const_cast<Mesh*>(mesh)->ComputeNVertices();

    int ne = mesh->GetNE();
    int nse = mesh->GetNSE();
    int nseg = mesh->GetNSeg();
    int np = mesh->GetNP();
    int nv = mesh->GetNV(); 

    if (id == 0)
      PrintMessage (3, "Update mesh topology");

    (*testout) << " UPDATE MESH TOPOLOGY " << endl; 
    (*testout) << "ne   = " << ne << endl;
    (*testout) << "nse  = " << nse << endl;
    (*testout) << "nseg = " << nseg << endl;
    (*testout) << "np   = " << np << endl;
    (*testout) << "nv   = " << nv << endl;

    static Timer t_topology_update_setup_tables("Topology::Update setup tables"); t_topology_update_setup_tables.Start();
    Array<int, PointIndex> cnt(nv);

    /*
      generate:
      vertex to element 
      vertex to surface element
      vertex to segment 
    */

    if (buildvertex2element)
      {
        timer_tables.Start();
        vert2element = mesh->CreatePoint2ElementTable();
        vert2surfelement = mesh->CreatePoint2SurfaceElementTable(0);

        vert2segment = ngcore::CreateSortedTable<SegmentIndex, PointIndex>( mesh->LineSegments().Range(),
                                                                            [&](auto & table, SegmentIndex segi)
                                                                            {
                                                                              const Segment & seg = (*mesh)[segi];
                                                                              table.Add (seg[0], segi);
                                                                              table.Add (seg[1], segi);
                                                                            }, np);
        
        vert2pointelement = ngcore::CreateSortedTable<PointElementIndex, PointIndex>( mesh->pointelements.Range(),
                                                                        [&](auto & table, PointElementIndex pei)
                                                                        {
                                                                          const Element0d & pointel = mesh->pointelements[pei];
                                                                          table.Add(pointel.pnum, pei);
                                                                        }, np);
        timer_tables.Stop();
      }


    t_topology_update_setup_tables.Stop();

    
    if (buildedges)
      {
        static Timer timer1("topology::buildedges");
        RegionTimer reg1(timer1);
        
        if (id == 0)
          PrintMessage (5, "Update edges ");
      
        {
          size_t maxedges = 0, maxsurfedges = 0;
          for (const auto & el : mesh->VolumeElements())
            maxedges = max (maxedges, size_t(GetNEdges (el.GetType())));
          for (const auto & el : mesh->SurfaceElements())
            maxsurfedges = max (maxsurfedges, size_t(GetNEdges (el.GetType())));
          edges.SetSize0();  edges.SetWidth (maxedges);  edges.SetSize (ne);
          surfedges.SetSize0();  surfedges.SetWidth (maxsurfedges);  surfedges.SetSize (nse);
        }
        segedges.SetSize(nseg);

        ParallelFor (ne, [this](auto i)
                     {
                       for (auto & e : edges[ElementIndex::FromNr0(i)])
                         e.Invalidate();
                     });
        ParallelFor (nse, [this](auto i)
                     {
                       for (auto & e : surfedges[SurfaceElementIndex::FromNr0(i)])
                         e.Invalidate();
                     });


        
        // keep existing edges
        static Timer te1("topology::edges vert2edge"); te1.Start();
        cnt = 0;
        for (auto i : edge2vert.Range())
          cnt[edge2vert[i][0]]++;
        DynamicTable<EdgeIndex, PointIndex> vert2edge (nv);
        for (auto i : edge2vert.Range())
          vert2edge.Add (edge2vert[i][0], i);

        te1.Stop();
        // ensure all coarse grid and intermediate level edges
        static Timer te2("topology::edges vert2vertcoarse"); te2.Start();
        cnt = 0;
        // for (int i = mesh->mlbetweennodes.Begin(); i < mesh->mlbetweennodes.End(); i++)
        for (PointIndex i : mesh->mlbetweennodes.Range())
          {
            PointIndices<2> parents = PointIndices<2>(mesh->mlbetweennodes[i]).Sort();
            if (parents[0].IsValid()) cnt[parents[0]]++;
          }
        DynamicTable<PointIndex, PointIndex> vert2vertcoarse (nv);
        // for (int i = mesh->mlbetweennodes.Begin(); i < mesh->mlbetweennodes.End(); i++)
        for (PointIndex i : mesh->mlbetweennodes.Range())
          {
            PointIndices<2> parents = PointIndices<2>(mesh->mlbetweennodes[i]).Sort();
            if (parents[0].IsValid()) vert2vertcoarse.Add (parents[0], parents[1]);
          }



        te2.Stop();
        static Timer te3("topology::edges max_edge_on_vertex"); te3.Start();
        int max_edge_on_vertex = 0;
        for (PointIndex pi : Range(PointIndex::FromNr0(0), PointIndex::FromNr0(nv)))
          {
            int onv = vert2edge[pi].Size() + vert2vertcoarse[pi].Size() +
              4*(vert2element)[pi].Size() + 2*(vert2surfelement)[pi].Size() + (vert2segment)[pi].Size();
            max_edge_on_vertex = max (onv, max_edge_on_vertex);
          }

        
        te3.Stop();
        // count edges associated with vertices
        static Timer te4("topology::edges count pass"); te4.Start();
        cnt = 0;

        ParallelForRange
          (mesh->GetNV(), // Points().Size(),
           [&] (IntRange r)
           {
             auto begin = r.First();
             auto end = r.Next();
             // INDEX_CLOSED_HASHTABLE<int> v2eht(2*max_edge_on_vertex+10);
             ngcore::ClosedHashTable<PointIndex, int> v2eht(2*max_edge_on_vertex+10);
             for (PointIndex v = begin+IndexBASE<PointIndex>();
                  v < end+IndexBASE<PointIndex>(); v++)
               {
                 v2eht.DeleteData();
                 for (EdgeIndex ednr : vert2edge[v])
                   {
                     PointIndex v2 = edge2vert[ednr][1];
                     v2eht.Set (v2, ednr.Nr0());
                   }

                 size_t usedold = v2eht.UsedElements();
                 
                 for (PointIndex v2 : vert2vertcoarse[v])
                   v2eht.Set (v2, 33);   // some value                   
                 
                 LoopOverEdges (*mesh, *this, v,
                                [&] (PointIndices<2> edge, AnyElementIndex elnr, int loc_edge, int element_dim)
                                {
                                  v2eht.Set (edge[1], 33); // something                                  
                                });
                 
                 cnt[v] = v2eht.UsedElements()-usedold;
               }
           }, TasksPerThread(4) );

        te4.Stop();
        // accumulate number of edges
        static Timer te5("topology::edges prefix+resize"); te5.Start();
        int ned = edge2vert.Size();

        for (auto v : cnt.Range())
          {
            auto hv = cnt[v];
            cnt[v] = ned;
            ned += hv;
          }
        edge2vert.SetSize(ned);
        edge2segment.SetSize(ned);
        edge2segment = SegmentIndex::INVALID;
        te5.Stop();
        static Timer te6("topology::edges fill pass"); te6.Start();

        // INDEX_CLOSED_HASHTABLE<int> v2eht(2*max_edge_on_vertex+10);
        // Array<int> vertex2;
        // for (PointIndex v = IndexBASE<PointIndex>(); v < nv+IndexBASE<PointIndex>(); v++)

        ParallelForRange
          (mesh->GetNV(), // Points().Size(),
           [&] (IntRange r)
           {
             auto begin = r.First();
             auto end = r.Next();
             // INDEX_CLOSED_HASHTABLE<int> v2eht(2*max_edge_on_vertex+10);
             ngcore::ClosedHashTable<PointIndex, int> v2eht(2*max_edge_on_vertex+10);

             Array<PointIndex> vertex2;
             for (PointIndex v = begin+IndexBASE<PointIndex>();
                  v < end+IndexBASE<PointIndex>(); v++)
               {
                 int ned = cnt[v];
                 v2eht.DeleteData();            
                 vertex2.SetSize0 ();
                 
                 for (EdgeIndex ednr : vert2edge[v])
                   {
                     PointIndex v2 = edge2vert[ednr][1];
                     v2eht.Set (v2, ednr.Nr0());
                   }
                 
                 for (PointIndex v2 : vert2vertcoarse[v])
                   if (!v2eht.Used(v2))
                     {
                       v2eht.Set (v2, 33);   // some value
                       vertex2.Append (v2);
                     }
                 
                 LoopOverEdges (*mesh, *this, v,
                                [&](PointIndices<2> edge, AnyElementIndex elnr, int loc_edge, int element_dim)
                                {
                                  size_t pos;
                                  if (v2eht.PositionCreate(edge[1], pos))
                                    {
                                      vertex2.Append (edge[1]);
                                      v2eht.SetData (pos, 33);
                                    }
                                  /*
                                  if (!v2eht.Used(edge[1]))
                                    {
                                      vertex2.Append (edge[1]);
                                      v2eht.Set (edge[1], 33); 
                                    }
                                  */
                                });
                 
                 QuickSort (vertex2);

                 /*
                 for (int j = 0; j < vertex2.Size(); j++)
                   {
                     v2eht.Set (vertex2[j], ned);
                     edge2vert[ned] = { v, vertex2[j] };
                     ned++;
                   }
                 */
                 for (auto v2 : vertex2)
                   {
                     v2eht.Set (v2, ned);
                     edge2vert[EdgeIndex::FromNr0(ned)] = { v, v2 };
                     ned++;
                   }
                 
                 LoopOverEdges (*mesh, *this, v,
                                [&](PointIndices<2> edge, AnyElementIndex elnr, int loc_edge, int element_dim)
                                {
                                  EdgeIndex edgenum = EdgeIndex::FromNr0 (v2eht.Get(edge[1]));
                                  switch (element_dim)
                                    {
                                    case 3:
                                      edges[ElementIndex(elnr)][loc_edge] = edgenum;
                                      break;
                                    case 2:
                                      surfedges[SurfaceElementIndex(elnr)][loc_edge] = edgenum;
                                      break;
                                    case 1:
                                      segedges[SegmentIndex(elnr)] = edgenum;
                                      edge2segment[edgenum] = SegmentIndex(elnr);
                                      break;
                                    }
                                });
               }
           }, TasksPerThread(4) );


        te6.Stop();
        if (build_parent_edges)
        {
          static Timer t("build_hierarchy"); RegionTimer reg(t);
          cnt = 0;
          for (auto verts : edge2vert) cnt[verts[0]]++;
          DynamicTable<EdgeIndex, PointIndex> vert2edge (nv);
          for (auto i : edge2vert.Range())
            vert2edge.Add (edge2vert[i][0], i);

          // build edge hierarchy:
          parent_edges.SetSize (ned);
          parent_edges = { -1, { EdgeIndex::INVALID, EdgeIndex::INVALID, EdgeIndex::INVALID } };

          for (auto i : parent_edges.Range())
          {
            auto verts = edge2vert[i];  // 2 vertices of edge

            if (verts[0] >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>() ||
                verts[1] >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
              continue;

            auto pa0 = mesh->mlbetweennodes[verts[0]]; // two parent vertices of v0
            auto pa1 = mesh->mlbetweennodes[verts[1]]; // two parent vertices of v1

            // both vertices are on coarsest mesh
            if (!pa0[0].IsValid() && !pa1[0].IsValid())
              continue;

            int issplitedge = 0;
            if (pa0[0] == verts[1] || pa0[1] == verts[1])
              issplitedge = 1;
            if (pa1[0] == verts[0] || pa1[1] == verts[0])
              issplitedge = 2;

            if (issplitedge)
            {
              // cout << "split edge " << endl;
              // edge is obtained by splitting one edge into two parts:
              auto paedge = issplitedge == 1 ? pa0 : pa1;

              if (paedge[0] > paedge[1]) 
                Swap (paedge[0], paedge[1]);

              for (EdgeIndex ednr : vert2edge[paedge[0]])
                if (auto cverts = edge2vert[ednr]; cverts[1] == paedge[1])
                {
                  int orient = (paedge[0] == verts[0] || paedge[1] == verts[1]) ? 1 : 0;
                  parent_edges[i] = { orient, { ednr, EdgeIndex::INVALID, EdgeIndex::INVALID } };                         
                }
            }
            else
            {
              bool bisect_edge = false;
              // edge is splitting edge in middle of triangle:
              for (int j = 1; j <= 2; j++)
              {
                IVec<2,PointIndex> paedge1, paedge2, paedge3;
                int orient_inner = 0;
                if (j == 1)
                {
                  paedge1 = { pa0[0], verts[1] };
                  paedge2 = { pa0[1], verts[1] };
                  paedge3 = { pa0[0], pa0[1] };
                  orient_inner = 0;
                }
                else
                {
                  paedge1 = { pa1[0], verts[0] };
                  paedge2 = { pa1[1], verts[0] };
                  paedge3 = { pa1[0], pa1[1] };
                  orient_inner = 1;
                }
                if (paedge1[0] > paedge1[1]) 
                  Swap (paedge1[0], paedge1[1]);
                if (paedge2[0] > paedge2[1]) 
                  Swap (paedge2[0], paedge2[1]);
                if (paedge3[0] > paedge3[1]) 
                  Swap (paedge3[0], paedge3[1]);

                // if first vertex number is -1, then don't try to find entry in node2edge hash table
                if ( !paedge1[0].IsValid() || !paedge2[0].IsValid() )
                  continue;

                EdgeIndex paedgenr1 = EdgeIndex::INVALID, paedgenr2 = EdgeIndex::INVALID, paedgenr3 = EdgeIndex::INVALID;
                int orient1 = 0, orient2 = 0;
                for (EdgeIndex ednr : vert2edge[paedge1[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge1[1])
                  {
                    paedgenr1 = ednr;
                    orient1 = (paedge1[0] == verts[0] || paedge1[1] == verts[1]) ? 1 : 0;
                  }
                for (EdgeIndex ednr : vert2edge[paedge2[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge2[1])
                  {
                    paedgenr2 = ednr;
                    orient2 = (paedge2[0] == verts[0] || paedge2[1] == verts[1]) ? 1 : 0;
                  }

                for (EdgeIndex ednr : vert2edge[paedge3[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge3[1])
                    paedgenr3 = ednr;

                if (paedgenr1.IsValid() && paedgenr2.IsValid()){
                  bisect_edge = true;
                  parent_edges[i] = { orient1+2*orient2+4*orient_inner, { paedgenr1, paedgenr2, paedgenr3 } };
                }
              }

              if (!bisect_edge) // not a bisect edge (then a red edge)
              {
                IVec<2,PointIndex> paedge1, paedge2, paedge3;
                int orient1 = 0, orient2 = 0, orient3=0;
                // int orient_inner = 0;
                paedge1 = IVec<2,PointIndex> (pa0[0], pa0[1]);
                paedge2 = IVec<2,PointIndex> (pa1[0], pa1[1]);
                // find common vertex and the third pa edge
                if (pa0[0]==pa1[0]){// 00
                  //orient1 = 0; 
                  orient2 = 1; 
                  if (pa0[1]<pa1[1]){
                    orient3 = 1;
                    paedge3 = IVec<2,PointIndex> (pa0[1], pa1[1]);
                  }else{
                    //orient3 = 0;
                    paedge3 = IVec<2,PointIndex> (pa1[1], pa0[1]);
                  }
                }
                else if (pa0[0]==pa1[1]){//01
                  //orient1 = 0; 
                  //orient2 = 0; 
                  if (pa0[1]<pa1[0]){
                    orient3 = 1;
                    paedge3 = IVec<2,PointIndex> (pa0[1], pa1[0]);
                  }else{
                    //orient3 = 0;
                    paedge3 = IVec<2,PointIndex> (pa1[0], pa0[1]);
                  }
                }
                else if (pa0[1]==pa1[0]){//10
                  orient1 = 1; 
                  orient2 = 1; 
                  if (pa0[0]<pa1[1]){
                    orient3 = 1;
                    paedge3 = IVec<2,PointIndex> (pa0[0], pa1[1]);
                  }else{
                    //orient3 = 0;
                    paedge3 = IVec<2,PointIndex> (pa1[1], pa0[0]);
                  }
                }
                else if (pa0[1]==pa1[1]){//11
                  orient1 = 1; 
                  //orient2 = 0; 
                  if (pa0[0]<pa1[0]){
                    orient3 = 1;
                    paedge3 = IVec<2,PointIndex> (pa0[0], pa1[0]);
                  }else{
                    //orient3 = 0;
                    paedge3 = IVec<2,PointIndex> (pa1[0], pa0[0]);
                  }
                }

                EdgeIndex paedgenr1 = EdgeIndex::INVALID, paedgenr2 = EdgeIndex::INVALID, paedgenr3 = EdgeIndex::INVALID;
                for (EdgeIndex ednr : vert2edge[paedge1[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge1[1])
                    paedgenr1 = ednr;
                for (EdgeIndex ednr : vert2edge[paedge2[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge2[1])
                    paedgenr2 = ednr;

                for (EdgeIndex ednr : vert2edge[paedge3[0]])
                  if (auto cverts = edge2vert[ednr]; cverts[1] == paedge3[1])
                    paedgenr3 = ednr;

                parent_edges[i] = { 8+orient1+2*orient2+4*orient3, { paedgenr1, paedgenr2, paedgenr3 } };

                //cout <<8+orient1+2*orient2+4*orient3  <<":"<<paedgenr1 <<", "<< paedgenr2 << ", "<< paedgenr3 << endl;
              }


              // TODO: quad edges
              /*
                 if (parentedges[i][0] == -1)
                 {
              // quad split
              if (pa1[0] != pa2[0] && 
              pa1[0] != pa2[1] && 
              pa1[1] != pa2[0] && 
              pa1[1] != pa2[1])
              for (int j = 1; j <= 2; j++)
              {
              IVec<2> paedge1, paedge2;
              if (j == 1)
              {
              paedge1 = IVec<2> (pa1[0], pa2[0]);
              paedge2 = IVec<2> (pa1[1], pa2[1]);
              }
              else
              {
              paedge1 = IVec<2> (pa1[0], pa2[1]);
              paedge2 = IVec<2> (pa1[1], pa2[0]);
              }

              int paedgenr1 = 0, paedgenr2 = 0;
              int orient1 = 1, orient2 = 1;

              if (paedge1[0] > paedge1[1]) 
              {
              Swap (paedge1[0], paedge1[1]);
              orient1 = 0;
              }
              if (paedge2[0] > paedge2[1]) 
              {
              Swap (paedge2[0], paedge2[1]);
              orient2 = 0;
              }

              if ( paedge1[0] == -1 || paedge2[0] == -1 )
              continue;

              if (node2edge.Used (paedge1) && node2edge.Used (paedge2))
              {
              paedgenr1 = node2edge.Get (paedge1);
              paedgenr2 = node2edge.Get (paedge2);
              parentedges[i][0] = 2 * paedgenr1 + orient1;            
              parentedges[i][1] = 2 * paedgenr2 + orient2;            
              }
              }
              }

              if (parentedges[i][0] == -1)
              {
              // triangle split into quad+trig (from anisotropic pyramids)
              for (int j = 0; j < 2; j++)
              for (int k = 0; k < 2; k++)
              {
              IVec<2> paedge (pa1[1-j], pa2[1-k]);
              int orientpa = 1;
              if (paedge[0] > paedge[1]) 
              {
              Swap (paedge[0], paedge[1]);
              orientpa = 0;
              } 
              if (pa1[j] == pa2[k] && node2edge.Used(paedge))
              {
              int paedgenr = node2edge.Get (paedge);
              parentedges[i][0] = 2 * paedgenr + orientpa;
              }
              }

              }
              */
            }

          }

          /*
             for (int i : Range(parent_edges))
             {
             auto [info, nrs] = parent_edges[i];
             cout << "edge " << i << " has " << info << ", nrs = " << nrs[0] << " " << nrs[1] << endl;
             }
             */
        }
      }
    

    // edge hashtable:: needed for getting parent faces 
    ngcore::ClosedHashTable<SortedPointIndices<2>, int> v2e(nv);
    if (build_parent_faces)
      for (auto i : Range(edge2vert))
        {
          auto edge = edge2vert[i];
          SortedPointIndices<2> e2(edge[0], edge[1]);
          v2e[e2] = i.Nr0();
        }

    
    // generate faces
    if (buildfaces) 
      {
        static Timer timer2("topology::buildfaces");
        // static int timer2a = NgProfiler::CreateTimer ("topology::buildfacesa");
        // static int timer2b = NgProfiler::CreateTimer ("topology::buildfacesb");
        // static int timer2b1 = NgProfiler::CreateTimer ("topology::buildfacesb1");
        // static int timer2c = NgProfiler::CreateTimer ("topology::buildfacesc");
        RegionTimer reg2 (timer2);

        if (id == 0)
          PrintMessage (5, "Update faces ");

        // NgProfiler::StartTimer (timer2a);

        {
          size_t maxfaces = 0;
          for (const auto & el : mesh->VolumeElements())
            maxfaces = max (maxfaces, size_t(GetNFaces (el.GetType())));
          faces.SetSize0();  faces.SetWidth (maxfaces);  faces.SetSize (ne);
        }
        surffaces.SetSize(nse);
  

        static Timer tf1("topology::faces vert2oldface"); tf1.Start();
        cnt = 0;
        for (auto i : face2vert.Range())
          cnt[face2vert[i][0]]++;
        DynamicTable<FaceIndex, PointIndex> vert2oldface(nv);
        for (auto i : face2vert.Range())
          vert2oldface.Add (face2vert[i][0], i);

        tf1.Stop();
        // find all potential intermediate faces
        Array<SortedPointIndices<3>> intermediate_faces;
        if (build_parent_faces)
          {
            for (ElementIndex ei : mesh->VolumeElements().Range())
              for (int i = 0; i < 4; i++)
                {
                  Element2d face;
                  // cout << "element: " << (*mesh)[ei].PNums() << endl;
                  (*mesh)[ei].GetFace(i+1, face);
                  // cout << "face " << face.PNums() << endl;
                  IVec<3,PointIndex> f3 = { face[0], face[1], face[2] };
                  for (int j = 0; j < 3; j++)
                    {
                      PointIndex v = f3[j];
                      if (v >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
                        continue;

                      auto pa = mesh->mlbetweennodes[v];
                      for (int k = 0; k < 2; k++)
                        if (f3.Contains(pa[k]))
                          {
                            PointIndex v0 = pa[k]; // also in face
                            PointIndex v1 = pa[1-k];
                            PointIndex v2 = f3[0]-v+f3[1]-v0+f3[2];
                            // if there is an edge connecting v1 and v2, accept
                            // the new face
                            SortedPointIndices<2> parentedge(v1, v2);
                            if (v2e.Used(parentedge)){ 
                              SortedPointIndices<3> cf3 = { v0, v1, v2 };
                              // cout << "intermediate: " << cf3 << " of " << f3 << endl;
                              intermediate_faces.Append (cf3);
                            }
                          }
                    }
                }

            for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
              {
                const Element2dRef & sel = (*mesh)[sei];
                IVec<3,PointIndex> f3 = { sel[0], sel[1], sel[2] };
                for (int j = 0; j < 3; j++)
                  {
                    PointIndex v = f3[j];
                    if (v >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
                      continue;
                    
                    auto pa = mesh->mlbetweennodes[v];
                    for (int k = 0; k < 2; k++)
                      if (f3.Contains(pa[k]))
                        {
                          PointIndex v0 = pa[k]; // also in face
                          PointIndex v1 = pa[1-k];
                          PointIndex v2 = f3[0]-v+f3[1]-v0+f3[2];
                          // if there is an edge connecting v1 and v2, accept
                          // the new face
                          SortedPointIndices<2> parentedge(v1, v2);
                          if (v2e.Used(parentedge)){ 
                            SortedPointIndices<3> cf3 = { v0, v1, v2 };
                            // cout << "intermediate: " << cf3 << " of " << f3 << endl;
                            intermediate_faces.Append (cf3);
                          }
                        }
                  }
              }

          }
        static Timer tf2("topology::faces intermediate+invalidate+max"); tf2.Start();
        cnt = 0;
        for (int i = 0; i < intermediate_faces.Size(); i++)
          cnt[intermediate_faces[i][0]]++;
        DynamicTable<int, PointIndex> vert2intermediate(nv);
        for (int i = 0; i < intermediate_faces.Size(); i++)
          vert2intermediate.Add (intermediate_faces[i][0], i);
        // cout << "vert2intermediate = " << endl << vert2intermediate << endl;

        
        for (ElementIndex elnr : T_Range<ElementIndex>(ne))
          for (auto & f : faces[elnr])
            f.Invalidate();
        

        int max_face_on_vertex = 0;
        for (PointIndex i = IndexBASE<PointIndex>(); i < nv+IndexBASE<PointIndex>(); i++)
          {
            int onv = vert2oldface[i].Size() + vert2element[i].Size() + vert2surfelement[i].Size();
            max_face_on_vertex = max (onv, max_face_on_vertex);
          }
        



        // NgProfiler::StopTimer (timer2a);
        // NgProfiler::StartTimer (timer2b);

        // INDEX_3_CLOSED_HASHTABLE<int> vert2face(2*max_face_on_vertex+10);         

        tf2.Stop();
        int oldnfa = face2vert.Size();

        // count faces associated with vertices
        static Timer tf3("topology::faces count pass"); tf3.Start();
        cnt = 0;
        // for (auto v : mesh.Points().Range())
        // NgProfiler::StartTimer (timer2b1);
        ParallelForRange
          (mesh->GetNV(), // Points().Size(),
           [&] (IntRange r)
            {
              // auto begin = r.First();
              // auto end = r.Next();
              // INDEX_3_CLOSED_HASHTABLE<int> vert2face(2*max_face_on_vertex+10);
              ClosedHashTable<PointIndices<3>, int> vert2face(4*max_face_on_vertex+16);
              // for (PointIndex v = begin+PointIndex::BASE;
              // v < end+PointIndex::BASE; v++)
              for (PointIndex v : Range(PointIndex::FromNr0(r.First()), PointIndex::FromNr0(r.Next())))                
                {
                  vert2face.SetSize(4*max_face_on_vertex+16);
                  
                  for (int j = 0; j < vert2oldface[v].Size(); j++)
                    {
                      FaceIndex fnr = vert2oldface[v][j];
                      PointIndices<3> face (face2vert[fnr][0],
                                    face2vert[fnr][1],
                                    face2vert[fnr][2]);
                      vert2face.Set (face, 33);  // something
                    }
                  int cnti = 0;

                  for (int j = 0; j < vert2intermediate[v].Size(); j++)
                    {
                      int fnr = vert2intermediate[v][j];
                      PointIndices<3> face (intermediate_faces[fnr][0],
                                    intermediate_faces[fnr][1],
                                    intermediate_faces[fnr][2]);
                      face.Sort();
                      if (!vert2face.Used(face))
                        {
                          cnti++;
                          vert2face.Set (face, 33); // something
                        }
                    }
                  LoopOverFaces (*mesh, *this, v,
                                 [&] (PointIndices<4> i4, AnyElementIndex elnr, int j, bool volume)
                                 {
                                   PointIndices<3> face(i4[0], i4[1], i4[2]);
                                   if (!vert2face.Used (face))
                                     {
                                       cnti++;
                                       vert2face.Set (face, 33); // something
                                     }
                                 });
                  cnt[v] = cnti;
                }
            }, TasksPerThread(4) );
        // NgProfiler::StopTimer (timer2b1);
        
        tf3.Stop();
        // accumulate number of faces
        static Timer tf4("topology::faces prefix+resize"); tf4.Start();
        int nfa = oldnfa;
        // for (auto v : Range(mesh->GetNV())) // Points().Range())
        // for (size_t v = 0; v < mesh->GetNV(); v++)
        for (auto v : cnt.Range())
          {
            auto hv = cnt[v];
            cnt[v] = nfa;
            nfa += hv;
          }
        face2vert.SetSize(nfa);
        tf4.Stop();
        static Timer tf5("topology::faces fill pass"); tf5.Start();

        ParallelForRange
          (mesh->GetNV(),
           [&] (IntRange r)
            {
              // auto begin = r.First();
              // auto end = r.Next();
              // INDEX_3_CLOSED_HASHTABLE<int> vert2face(2*max_face_on_vertex+10);
              ClosedHashTable<PointIndices<3>, int> vert2face(4*max_face_on_vertex+16);
              /*
              for (PointIndex v = begin+PointIndex::BASE;
                   v < end+PointIndex::BASE; v++)
              */
              for (PointIndex v : Range(PointIndex::FromNr0(r.First()), PointIndex::FromNr0(r.Next())))
                {
                  int first_fa = cnt[v];
                  int nfa = first_fa;
                  vert2face.SetSize(4*max_face_on_vertex+16);
                  
                  for (int j = 0; j < vert2oldface[v].Size(); j++)
                    {
                      FaceIndex fnr = vert2oldface[v][j];
                      PointIndices<3> face (face2vert[fnr][0], 
                                    face2vert[fnr][1],
                                    face2vert[fnr][2]);
                      vert2face.Set (face, fnr.Nr0());
                    }
                  
                  for (int j = 0; j < vert2intermediate[v].Size(); j++)
                    {
                      int fnr = vert2intermediate[v][j];
                      PointIndices<3> face (intermediate_faces[fnr][0],
                                    intermediate_faces[fnr][1],
                                    intermediate_faces[fnr][2]);
                      face.Sort();
                      /*
                      if (!vert2face.Used(face))
                        {
                          face2vert[nfa] = { face[0], face[1], face[2], 0 }; // i4;
                          vert2face.Set (face, nfa);
                          nfa++;
                        }
                      */
                      size_t pos;
                      if (vert2face.PositionCreate(face, pos))
                        {
                          face2vert[FaceIndex::FromNr0(nfa)] = { face[0], face[1], face[2], PointIndex::INVALID };
                          vert2face.SetData (pos, face, nfa);
                          nfa++;
                        }
                      
                    }
                  
                  LoopOverFaces (*mesh, *this, v,
                                 [&] (PointIndices<4> i4, AnyElementIndex elnr, int j, bool volume)
                                 {
                                   PointIndices<3> face(i4[0], i4[1], i4[2]);
                                   /*
                                   if (!vert2face.Used (face))
                                     {
                                       face2vert[nfa] = { i4[0], i4[1], i4[2], i4[3] }; // i4;
                                       vert2face.Set (face, nfa);
                                       nfa++;
                                     }
                                   */
                                   size_t pos;
                                   if (vert2face.PositionCreate(face, pos))
                                     {
                                       face2vert[FaceIndex::FromNr0(nfa)] = { i4[0], i4[1], i4[2], i4[3] };
                                       vert2face.SetData (pos, face, nfa);
                                       nfa++;
                                     }
                                 });
                  
                  
                  QuickSort (face2vert.Range(first_fa, nfa));
                  
                  for (int j = first_fa; j < nfa; j++)
                    {
                      FaceIndex fj = FaceIndex::FromNr0(j);
                      if (face2vert[fj][0] == v)
                        {
                          PointIndices<3> face (face2vert[fj][0], 
                                        face2vert[fj][1], 
                                        face2vert[fj][2]);
                          vert2face.Set (face, j);
                        }
                      else
                        break;
                    }
                  
                  
                  LoopOverFaces (*mesh, *this, v,
                                 [&] (PointIndices<4> i4, AnyElementIndex elnr, int j, bool volume)
                                 {
                                   PointIndices<3> face(i4[0], i4[1], i4[2]);
                                   FaceIndex facenum = FaceIndex::FromNr0 (vert2face.Get(face));
                                   if (volume)
                                     faces[ElementIndex(elnr)][j] = facenum;
                                   else
                                     surffaces[SurfaceElementIndex(elnr)] = facenum;
                                 });
                }
            }, TasksPerThread(4) );
        

        // *testout << "face2vert = " << endl << face2vert << endl;

        // NgProfiler::StopTimer (timer2b);
        // NgProfiler::StartTimer (timer2c);


        tf5.Stop();
        static Timer tf6("topology::faces face2surfel"); tf6.Start();
        face2surfel.SetSize (nfa);
        face2surfel = SurfaceElementIndex::INVALID;
        for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
          face2surfel[GetFace(sei)] = sei;
        tf6.Stop();

        /*
          cout << "build table complete" << endl;

          cout << "faces = " << endl;

          cout << "face2vert = " << endl << face2vert << endl;
          cout << "surffaces = " << endl << surffaces << endl;
          cout << "face2surfel = " << endl << face2surfel << endl;
        */

        
        surf2volelement.SetSize (nse);
        surf2volelement = IVec<2,ElementIndex>(ElementIndex::INVALID, ElementIndex::INVALID);

        static Timer t_topology_update_build_surf2vol("Topology::Update build surf2vol"); t_topology_update_build_surf2vol.Start();        
        // every volume neighbour takes its own slot, then the larger element
        // number goes first
        Array<std::atomic<int>, SurfaceElementIndex> nvolel(nse);
        ParallelFor (nse, [&nvolel](auto i)
                     { nvolel[SurfaceElementIndex::FromNr0(i)].store (0, std::memory_order_relaxed); });
        std::atomic<size_t> nmore_than_two{0};
        ParallelFor (ne, [this, &nvolel, &nmore_than_two](auto i)
                     {
                       for (FaceIndex fnum : faces[ElementIndex::FromNr0(i)])
                         if (fnum.IsValid() && face2surfel[fnum].IsValid())
                           {
                             SurfaceElementIndex sel = face2surfel[fnum];
                             int slot = nvolel[sel].fetch_add (1, std::memory_order_relaxed);
                             if (slot < 2)
                               surf2volelement[sel][slot] = ElementIndex::FromNr0(i);
                             else if (slot == 2)
                               nmore_than_two.fetch_add (1, std::memory_order_relaxed);
                           }
                     });
        if (nmore_than_two > 0)
          PrintWarning ("Topology: ", size_t(nmore_than_two), " surface elements have more than two volume elements, the others are dropped");
        ParallelFor (nse, [this](auto i)
                     {
                       auto & s2v = surf2volelement[SurfaceElementIndex::FromNr0(i)];
                       if (s2v[1].IsValid() && s2v[1] > s2v[0]) swap (s2v[0], s2v[1]);
                     });
        t_topology_update_build_surf2vol.Stop();

        face2vert.SetAllocSize (face2vert.Size());

        // face table complete


        static Timer t_topology_update_count_face_els("Topology::Update count face_els"); t_topology_update_count_face_els.Start();
        Array<short int, FaceIndex> face_els(nfa), face_surfels(nfa);
        face_els = 0;
        face_surfels = 0;

        ParallelForRange
          (ne,
           [&] (IntRange r)
            {
              /*
              Array<int> hfaces;              
              for (ElementIndex ei : r)
              {
                  GetElementFaces (ei+1, hfaces);
                  for (auto f : hfaces)
                    AsAtomic(face_els[f-1])++;
                }
              */
              for (auto i : r)
                for (auto f : GetFaces(ElementIndex::FromNr0(i)))
                  AsAtomic(face_els[f])++;
              
            }, TasksPerThread(4));
        /*
        for (int i = 1; i <= nse; i++)
          face_surfels[GetSurfaceElementFace1 (i)-1]++;
        */
        for (auto sei : Range(mesh->SurfaceElements()))
          face_surfels[GetFace(sei)]++;          
        t_topology_update_count_face_els.Stop();


        if (ne)
          {
            int cnt_err = 0;
            for (auto i : face_els.Range())
              {
                /*
                  (*testout) << "face " << i << " has " << int(face_els[i]) << " els, " 
                  << int(face_surfels[i]) << " surfels, tot = "
                  << face_els[i] + face_surfels[i] << endl; 
                */
                if (face_els[i] + face_surfels[i] == 1)
                  {
                    cnt_err++;
                    if ( ntasks > 1 )
                      continue;
                    else
                      {
                        (*testout) << "illegal face : " << i.Nr0() << ", cnt = " << face_els[i]+face_surfels[i] << endl;
                        (*testout) << "points = "
                                   << face2vert[i][0] << ","
                                   << face2vert[i][1] << ","
                                   << face2vert[i][2] << ","
                                   << face2vert[i][3] 
                                   << endl;
                        (*testout) << "pos = ";
                        for (int j = 0; j < 4; j++)
                          if (face2vert[i][j].IsValid())
                            (*testout) << (*mesh)[(PointIndex)face2vert[i][j]] << " ";
                        (*testout) << endl;

                        FlatArray<const ElementIndex> vertels = GetVertexElements (face2vert[i][0]);
                        for (int k = 0; k < vertels.Size(); k++)
                          {
                            int elfaces[10], orient[10];
                            int nf = GetElementFaces (vertels[k].Nr1(), elfaces, orient);
                            for (int l = 0; l < nf; l++)
                              if (elfaces[l] == i.Nr0())
                                {
                                  (*testout) << "is face of element " << vertels[k] << endl;
                            
                                  if (mesh->coarsemesh && mesh->hpelements->Size() == mesh->GetNE() )
                                    {
                                      const HPRefElement & hpref_el =
                                        (*mesh->hpelements) [ mesh->GetHpElnr(vertels[k])];
                                      (*testout) << "coarse eleme = " << hpref_el.coarse_elnr << endl;
                                    }

                                }
                          }
                      }
                  }
              }

            if (cnt_err && ntasks == 1)
              cout << IM(5) << cnt_err << " elements are not matching !!!" << endl;
          }
        // NgProfiler::StopTimer (timer2c);


        if (build_parent_faces)
          {
            // tets only
            if (id == 0)
              PrintMessage (5, "build face hierarchy");

            // cout << "f2v = " << face2vert << endl;
            
            ngcore::ClosedHashTable<PointIndices<3>, FaceIndex> v2f(nv);
            for (auto i : Range(face2vert))
              {
                auto face = face2vert[i];
                PointIndices<3> f3(face[0], face[1], face[2]);
                f3.Sort();
                v2f[f3] = i;
              }

            // cout << "v2f:" << endl << v2f << endl;
            
            parent_faces.SetSize (nfa);
            parent_faces = { -1, { FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };

            for (auto i : parent_faces.Range())
              {
                IVec<3,PointIndex> f3(face2vert[i][0], face2vert[i][1], face2vert[i][2]);


                // face on coarses level ?
                bool all_vert_coarse = true;
                for (int k = 0; k < 3; k++)
                  {
                    PointIndex vb = f3[k]; 
                    if (vb >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
                      continue;
                    auto parents = mesh->mlbetweennodes[vb];
                    if (parents[0] >= IndexBASE<PointIndex>())
                      all_vert_coarse = false;
                  }
                if (all_vert_coarse) continue;

                
                
                // find a vertex, such that one of its parent is a trig vertex
                bool issplit = false;
                for (int k = 0; k < 3; k++)
                  {
                    PointIndex vb = f3[k]; // assume vb as the new bisect vert
                    if (vb >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
                      continue;
                    auto parents = mesh->mlbetweennodes[vb];
                    
                    // is face part of one parent face (boundary-face) ?
                    for (int j = 0; j < 2; j++)
                      {
                        if (f3.Contains(parents[j]))
                          {
                            PointIndex v0 = parents[j];
                            PointIndex v1 = parents[1-j];
                            
                            // the third one, on the tip
                            PointIndex v2 = f3[0]-v0+f3[1]-vb+f3[2];
                            
                            // if there is an edge connecting v1 and v2, accept
                            // the new face
                            SortedPointIndices<2> parentedge(v1, v2);
                            if (v2e.Used(parentedge)){ 
                              PointIndices<3> parentverts(v0, v1, v2);
                              parentverts.Sort();

                              int classnr = 0;
                              if (v2 > vb) { Swap (v2, vb); classnr += 1; }                            
                              if (v0 > v1) { Swap (v0, v1); classnr += 2; }
                              if (v1 > v2) { Swap (v1, v2); classnr += 4; }
                              if (v0 > v1) { Swap (v0, v1); classnr += 8; }

                              if (v2f.Used(parentverts))
                              {
                                FaceIndex pafacenr = v2f[parentverts];
                                // cout << "parent-face = " << pafacenr << endl;
                                parent_faces[i] = { classnr, { pafacenr, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                              }
                              else
                              {
                                cout << "missing parent face: " << parentverts << endl;
                              }
                              issplit=true;
                              break;
                            }
                          }
                        }
                  }

                /*
                // is face a new face (bisect-face) ?
                if (!issplit)
                  for (int k = 0; k < 3; k++)
                    {
                      PointIndex vb = f3[k]; // assume vb as the new bisect vert
                      if (vb >= mesh->mlbetweennodes.Size()+PointIndex::BASE)
                        continue;
                      auto parents = mesh->mlbetweennodes[vb];

                      PointIndex v0 = parents[0];
                      PointIndex v1 = parents[1];
                      PointIndex v2 = f3[(k+1)%3];
                      PointIndex v3 = f3[(k+2)%3];
                      IVec<3> parentedge1(v0, v2);
                      parentedge1.Sort();
                      IVec<3> parentedge2(v0, v3);
                      parentedge2.Sort();
                      IVec<3> parentedge3(v1, v2);
                      parentedge3.Sort();
                      IVec<3> parentedge4(v1, v3);
                      parentedge4.Sort();
                      // if edges [v0,v2], [v0, v3], [v1,v2], [v1,v3] exists
                      // then vb is the bisecting edge
                      if (v2e.Used(parentedge1) && v2e.Used(parentedge2) 
                          && v2e.Used(parentedge3) && v2e.Used(parentedge4) 
                         ){
                        int classnr;
                        if (k==2){// vb is the largest vert: 6 cases
                          // by default v0 < v1, v2 < v3
                          if (v1 < v2) classnr = 0;
                          else if (v1 < v3 && v0 < v2) classnr = 1;
                          else if (v0 < v2) classnr = 2;
                          else if (v1 < v3) classnr = 3;
                          else if (v0 < v3) classnr = 4;
                          else classnr = 5;
                        }else if (k==1){// vb is the second largest vert: 3 cases
                          // by default v0 < v1, v3 < v2
                          if (v1 < v3) classnr = 6;
                          else if (v0 < v3) classnr = 7;
                          else classnr = 8;
                        }else {// vb is the third largest vert: 1 case
                          // by default v0 < v1 < vb <  v2 < v3
                          classnr=9;
                        }
                        PointIndices<3> parentverts1(v0, v2, v3);
                          parentverts1.Sort();
                        PointIndices<3> parentverts2(v1, v2, v3);
                          parentverts2.Sort();
                        PointIndices<3> parentverts3(v0, v1, v2);
                          parentverts3.Sort();
                        PointIndices<3> parentverts4(v0, v1, v3);
                          parentverts4.Sort();
                        FaceIndex pafacenr1 = FaceIndex::INVALID, pafacenr2 = FaceIndex::INVALID, pafacenr3 = FaceIndex::INVALID, pafacenr4 = FaceIndex::INVALID;
                        if (v2f.Used(parentverts1))
                        {
                          pafacenr1 = v2f[parentverts1];
                          // cout << "parent-face1 = " << pafacenr1<< endl ;
                        }
                        if (v2f.Used(parentverts2))
                        {
                          pafacenr2 = v2f[parentverts2];
                          // cout << "parent-face2 = " << pafacenr2<< endl  ;
                        }
                        if (v2f.Used(parentverts3))
                        {
                          pafacenr3 = v2f[parentverts3];
                          // cout << "parent-face3 = " << pafacenr3<< endl  ;
                        }
                        if (v2f.Used(parentverts4))
                        {
                          pafacenr4 = v2f[parentverts4];
                          // cout << "parent-face4 = " << pafacenr4<< endl  ;
                        }

                        if (k == 0 || k == 2)
                          parent_faces[i] = { classnr, { pafacenr2, pafacenr1,
                                                         pafacenr4, pafacenr3} };
                        else
                          parent_faces[i] = { classnr, { pafacenr2, pafacenr1,
                                                         pafacenr3, pafacenr4} };
                        break;
                      }
                    }
                */

                // is face a new face (bisect-face) ?
                if (!issplit)
                  for (int k = 0; k < 3; k++)
                    {
                      PointIndex vb = f3[k]; // assume vb as the new bisect vert
                      if (vb >= mesh->mlbetweennodes.Size()+IndexBASE<PointIndex>())
                        continue;
                      auto parents = mesh->mlbetweennodes[vb];

                      PointIndex v0 = parents[0];
                      PointIndex v1 = parents[1];
                      PointIndex v2 = f3[(k+1)%3];
                      PointIndex v3 = f3[(k+2)%3];
                      SortedPointIndices<2> parentedge1(v0, v2);
                      SortedPointIndices<2> parentedge2(v0, v3);
                      SortedPointIndices<2> parentedge3(v1, v2);
                      SortedPointIndices<2> parentedge4(v1, v3);

                      // if edges [v0,v2], [v0, v3], [v1,v2], [v1,v3] exists
                      // then vb is the bisecting edge
                      if (v2e.Used(parentedge1) && v2e.Used(parentedge2) 
                          && v2e.Used(parentedge3) && v2e.Used(parentedge4))
                        {
                          PointIndex verts[5] = { v0, v1, v2, v3, vb };
                          /*
                          cout << "verts5: ";
                          for (int j = 0; j < 5; j++)
                            cout << verts[j] << " ";
                          */
                          // classify permutation of verts
                          int classnr = 0;
                          for (int j = 0; j < 4; j++)
                            {
                              int maxk = 0;
                              for (int k = 0; k < 5-j; k++)
                                if (verts[k] > verts[maxk]) maxk = k;
                              // compress
                              for (int k = maxk; k < 4-j; k++)
                                verts[k] = verts[k+1];
                              classnr = maxk + (5-j) * classnr;
                            }
                          // cout << "classnr = " << classnr << endl;

                          PointIndices<3> parentverts1(v1, v2, v3);
                          parentverts1.Sort();
                          PointIndices<3> parentverts2(v0, v2, v3);
                          parentverts2.Sort();
                          PointIndices<3> parentverts3(v0, v1, v3);
                          parentverts3.Sort();
                          PointIndices<3> parentverts4(v0, v1, v2);
                          parentverts4.Sort();
                          
                          if (!v2f.Used(parentverts1) || !v2f.Used(parentverts2) ||
                              !v2f.Used(parentverts3) || !v2f.Used(parentverts4))
                            {
                              cout << "all edges are used, but not faces ????" << endl;
                              continue;
                            }
                                        
                          FaceIndex pafacenr1 = v2f[parentverts1];
                          FaceIndex pafacenr2 = v2f[parentverts2];
                          FaceIndex pafacenr3 = v2f[parentverts3];
                          FaceIndex pafacenr4 = v2f[parentverts4];

                          
                          parent_faces[i] = { classnr, { pafacenr1, pafacenr2,
                                                         pafacenr3, pafacenr4} };
                          
                          break;
                        }
                    }

                auto [info, nrs] = parent_faces[i];
                if (!nrs[0].IsValid()){
                  // hacking for tet red refinements
                  PointIndex v0 = f3[0];
                  auto pa0 = mesh->mlbetweennodes[v0];
                  auto pa1 = mesh->mlbetweennodes[f3[1]];
                  auto pa2 = mesh->mlbetweennodes[f3[2]];
                  // v0 is a coarse vertex ==> f3 is a boundary face
                  if (v0==pa1[0] || v0==pa1[1]){
                    if (pa1[0]==v0){// type 0: bottom left corner
                      PointIndices<3> parentverts(v0, pa1[1], pa2[1]);
                      FaceIndex pafacenr = v2f[parentverts];
                      parent_faces[i] = { 16, { pafacenr, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                      //cout << "f "<<i<<":pf "<< pafacenr<< "A" <<endl;
                    }else if (pa2[0]==v0) {// type 1: bottom right corner
                      PointIndices<3> parentverts(pa1[0], v0, pa2[1]);
                      FaceIndex pafacenr = v2f[parentverts];
                      parent_faces[i] = { 17, { pafacenr, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                      //cout << "f "<<i<<":pf "<< pafacenr<< "B" <<endl;
                    }else if (pa1[1]==v0){// type 2: top left corner
                      PointIndices<3> parentverts(pa1[0], pa2[0], v0);
                      FaceIndex pafacenr = v2f[parentverts];
                      parent_faces[i] = { 18, { pafacenr, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                      //cout << "f "<<i<<":pf "<< pafacenr<< "C" <<endl;
                    }else{
                      cout << "************************** unhandled parent-face case **********************" << endl;
                    }
                  }
                  else{// all vertices are on fine level [fff]
                    // Here we only work with boundary fff face
                    if (pa0[0]==pa1[0] && pa0[1]==pa2[0] && pa1[1]==pa2[1]){//type 3 bdry face
                      PointIndices<3> parentverts(pa0[0], pa0[1], pa1[1]);
                      FaceIndex pafacenr = v2f[parentverts];
                      parent_faces[i] = { 19, { pafacenr, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                      //cout << "f "<<i<<":pf "<< pafacenr<< "D" <<endl;
                    }else{// this is an interior face FIXME 
                      parent_faces[i] = { 20, { FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID, FaceIndex::INVALID } };
                      //cout << "face "<< i << ":"<< f3 <<" is an int face"<< endl;
                    }
                  }
                }
              }
          }
      }
    

 
 
  
    /* 
       for (i = 1; i <= ne; i++)
       {
       (*testout) << "Element " << i << endl;
       (*testout) << "PNums " << endl; 
       for( int l=1;l<=8;l++) *testout << mesh.VolumeElement(i).PNum(l) << "\t"; 
       *testout << endl; 
       (*testout) << "edges: " << endl;
       for (j = 0; j < 9; j++)
       (*testout) << edges.Elem(i)[j] << " ";
       (*testout) << "faces: " << endl;
       for (j = 0; j < 6; j++)m
       (*testout) << faces.Elem(i)[j] << " ";
       }

       for (i = 1; i <= nse; i++)
       {
       (*testout) << "SElement " << i << endl;
       (*testout) << "PNums " << endl; 
       for( int l=1;l<=4;l++) *testout << mesh.SurfaceElement(i).PNum(l) << "\t"; 
       *testout << endl; 
       }
    */
    timestamp = NextTimeStamp();
  }

  



  const Point<3> * MeshTopology :: GetVertices (ELEMENT_TYPE et)
  {
    static Point<3> segm_points [] = 
      { Point<3> (1, 0, 0),
        Point<3> (0, 0, 0) };
  
    static Point<3> trig_points [] = 
      { Point<3> ( 1, 0, 0 ),
        Point<3> ( 0, 1, 0 ),
        Point<3> ( 0, 0, 0 ) };

    static Point<3> quad_points [] = 
      { Point<3> ( 0, 0, 0 ),
        Point<3> ( 1, 0, 0 ),
        Point<3> ( 1, 1, 0 ),
        Point<3> ( 0, 1, 0 ) };

    static Point<3> tet_points [] = 
      { Point<3> ( 1, 0, 0 ),
        Point<3> ( 0, 1, 0 ),
        Point<3> ( 0, 0, 1 ),
        Point<3> ( 0, 0, 0 ) };

    static Point<3> pyramid_points [] =
      {
        Point<3> ( 0, 0, 0 ),
        Point<3> ( 1, 0, 0 ),
        Point<3> ( 1, 1, 0 ),
        Point<3> ( 0, 1, 0 ),
        Point<3> ( 0, 0, 1-1e-7 ),
      };    
  
    static Point<3> prism_points[] = 
      {
        Point<3> ( 1, 0, 0 ),
        Point<3> ( 0, 1, 0 ),
        Point<3> ( 0, 0, 0 ),
        Point<3> ( 1, 0, 1 ),
        Point<3> ( 0, 1, 1 ),
        Point<3> ( 0, 0, 1 )
      };


    static Point<3> hex_points [] = 
      { Point<3> ( 0, 0, 0 ),
        Point<3> ( 1, 0, 0 ),
        Point<3> ( 1, 1, 0 ),
        Point<3> ( 0, 1, 0 ),
        Point<3> ( 0, 0, 1 ),
        Point<3> ( 1, 0, 1 ),
        Point<3> ( 1, 1, 1 ),
        Point<3> ( 0, 1, 1 ) };


    switch (et)
      {
      case SEGMENT:
      case SEGMENT3:
        return segm_points;

      case TRIG:
      case TRIG6:
        return trig_points;

      case QUAD:
      case QUAD6:
      case QUAD8:
        return quad_points;

      case TET:
      case TET10:
        return tet_points;

      case PYRAMID:
        return pyramid_points;

      case PRISM:
      case PRISM12:
        return prism_points;

      case HEX:
        return hex_points;
      default:
        cerr << "Ng_ME_GetVertices, illegal element type " << et << endl;
      }
    return 0;
  }










  
  void MeshTopology :: GetElementFaces (int elnr, Array<int> & elfaces, bool withorientation) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);
    int nfa = GetNFaces (mesh->VolumeElement(ei).GetType());
    
    elfaces.SetSize (nfa);

    for (auto i : Range(nfa))
      // elfaces[i] = faces.Get(elnr)[i]+1;
      elfaces[i] = faces[ei][i].Nr1();
    
    if(withorientation)
    {
        for(auto & face : elfaces)
        {
            auto v = face2vert[FaceIndex::FromNr1(face)];
            if(v[3].IsValid())
                cerr << "GetElementFaces with orientation currently not supported for quads" << endl;

            int classnr = 0;
            if (v[0] > v[1]) { classnr++; }
            if (v[1] > v[2]) { classnr++; }
            if (v[2] > v[0]) { classnr++; }

            if(classnr==1)
                face = -face;
        }
    }
  }

  void MeshTopology :: GetElementEdgeOrientations (int elnr, Array<int> & eorient) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);    
    int ned = GetNEdges (mesh->VolumeElement(ei).GetType());
    eorient.SetSize (ned);
    for (int i = 1; i <= ned; i++)
      // eorient.Elem(i) = (edges.Get(elnr)[i-1] > 0) ? 1 : -1;
      // eorient.Elem(i) = (edges.Get(elnr)[i-1].orient) ? -1 : 1;
      eorient[i-1] = GetElementEdgeOrientation (elnr, i-1) ? -1 : 1;
  }

  void MeshTopology :: GetElementFaceOrientations (int elnr, Array<int> & forient) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);    
    int nfa = GetNFaces (mesh->VolumeElement(ei).GetType());
    forient.SetSize (nfa);
    for (int i = 1; i <= nfa; i++)
      // forient.Elem(i) = faces.Get(elnr)[i-1].forient;
      // forient.Elem(i) = (faces.Get(elnr)[i-1]-1) % 8;
      forient[i-1] = GetElementFaceOrientation(elnr, i-1);
  }


  
  int MeshTopology :: GetElementEdges (int elnr, int * eledges, int * orient) const
  {
    //  int ned = GetNEdges (mesh.VolumeElement(elnr).GetType());
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);
    if (mesh->GetDimension()==3 || 1)
      {
        auto eledges_ei = edges[ei];
        if (orient)
          {
            for (int i = 0; i < int(eledges_ei.Size()); i++)
              {
                /*
                if (!edges.Get(elnr)[i]) return i;
                eledges[i] = abs (edges.Get(elnr)[i]);
                orient[i] = (edges.Get(elnr)[i] > 0 ) ? 1 : -1;
                */
                
                // if (edges.Get(elnr)[i] == -1) return i;
                // eledges[i] = edges[ei].Get(elnr)[i]+1;
                if (!edges[ei][i].IsValid()) return i;
                eledges[i] = edges[ei][i].Nr1();
                
                // orient[i] = edges.Get(elnr)[i].orient ? -1 : 1;
                orient[i] = GetElementEdgeOrientation(elnr, i) ? -1 : 1;
              }
          }
        else
          {
            for (int i = 0; i < int(eledges_ei.Size()); i++)
              {
                if (!edges[ei][i].IsValid()) return i;
                eledges[i] = edges[ei][i].Nr1();
              }
          }
        return int(eledges_ei.Size());
      }
    else
      {
        throw NgException("rethink implementation");
        /*
          if (orient)
          {
          for (i = 0; i < 4; i++)
          {
          if (!surfedges.Get(elnr)[i]) return i;
          eledges[i] = abs (surfedges.Get(elnr)[i]);
          orient[i] = (surfedges.Get(elnr)[i] > 0 ) ? 1 : -1;
          }
          }
          else
          {
          if (!surfedges.Get(elnr)[i]) return i;
          for (i = 0; i < 4; i++)
          eledges[i] = abs (surfedges.Get(elnr)[i]);
          }
        */
        return 4;
        //      return GetSurfaceElementEdges (elnr, eledges, orient);
      }
  }

  int MeshTopology :: GetElementFaces (int elnr, int * elfaces, int * orient) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);
    
    //  int nfa = GetNFaces (mesh.VolumeElement(elnr).GetType());
    auto elfaces_ei = faces[ei];
    if (orient)
      {
        for (int i = 0; i < int(elfaces_ei.Size()); i++)
          {
            /*
            if (!faces.Get(elnr)[i]) return i;
            elfaces[i] = (faces.Get(elnr)[i]-1) / 8 + 1;
            orient[i] = (faces.Get(elnr)[i]-1) % 8;
            */
            // if (faces.Get(elnr)[i] == -1) return i;
            // elfaces[i] = faces.Get(elnr)[i]+1;
            if (!faces[ei][i].IsValid()) return i;
            elfaces[i] = faces[ei][i].Nr1();
            // orient[i] = faces.Get(elnr)[i].forient;
            orient[i] = GetElementFaceOrientation (elnr, i);
          }
      }
    else
      {
        for (int i = 0; i < int(elfaces_ei.Size()); i++)
          {
            if (!faces[ei][i].IsValid()) return i;
            elfaces[i] = faces[ei][i].Nr1();
          }
      }
    return int(elfaces_ei.Size());
  }

  


  /*
  FlatArray<EdgeIndex> MeshTopology :: GetEdges (SurfaceElementIndex elnr) const
  {
    return FlatArray<EdgeIndex>(GetNEdges ( (*mesh)[elnr].GetType()), &surfedges[elnr][0]);
  }

  FlatArray<EdgeIndex> MeshTopology :: GetEdges (ElementIndex elnr) const
  {
    return FlatArray<EdgeIndex>(GetNEdges ( (*mesh)[elnr].GetType()), &edges[elnr][0]);
  }

  FlatArray<FaceIndex> MeshTopology :: GetFaces (ElementIndex elnr) const
  {
    return FlatArray<FaceIndex>(GetNFaces ( (*mesh)[elnr].GetType()), &faces[elnr][0]);
  }
  */
  
  
  /*
  int MeshTopology :: GetSurfaceElementFace (int elnr) const
  {
    return surffaces[elnr-1]+1;
  }
  
  int MeshTopology :: GetFace (SurfaceElementIndex elnr) const
  {
    return surffaces[elnr].fnr;
  }
  */



  int MeshTopology :: GetSurfaceElementFaceOrientation (int elnr) const
  {
    // return (surffaces.Get(elnr)-1) % 8;
    // return surffaces.Get(elnr).forient;
    return GetSurfaceElementFaceOrientation2(elnr);
  }

  int MeshTopology :: GetSurfaceElementEdges (int elnr, int * eledges, int * orient) const
  {
    SurfaceElementIndex sei = IndexBASE<SurfaceElementIndex>() +(elnr-1);        
    int i;
    auto eledges_sei = surfedges[sei];
    if (mesh->GetDimension() == 3 || 1)
      {
        if (orient)
          {
            for (i = 0; i < int(eledges_sei.Size()); i++)
              {
                /*
                if (!surfedges.Get(elnr)[i]) return i;
                eledges[i] = abs (surfedges.Get(elnr)[i]);
                orient[i] = (surfedges.Get(elnr)[i] > 0 ) ? 1 : -1;
                */
                // if (surfedges.Get(elnr)[i] == -1) return i;
                // eledges[i] = surfedges.Get(elnr)[i]+1;
                if (!surfedges[sei][i].IsValid()) return i;
                eledges[i] = surfedges[sei][i].Nr1();
                // orient[i] = (surfedges.Get(elnr)[i].orient) ? -1 : 1;
                // orient[i] = GetSurfaceElementEdgeOrientation(elnr, i) ? -1 : 1;
                orient[i] = 1;

              }
          }
        else
          {
            for (i = 0; i < int(eledges_sei.Size()); i++)
              {
                if (!surfedges[sei][i].IsValid()) return i;
                eledges[i] = surfedges[sei][i].Nr1();
              }
          }
        return int(eledges_sei.Size());
      }
    else
      {
        /*
        eledges[0] = abs (segedges.Get(elnr));
        if (orient)
          orient[0] = segedges.Get(elnr) > 0 ? 1 : -1;
        */
        eledges[0] = segedges[SegmentIndex::FromNr1(elnr)].Nr1();
        if (orient)
          // orient[0] = segedges.Get(elnr).orient ? -1 : 1;
          // orient[0] = GetSegmentEdgeOrientation(elnr) ? -1 : 1;
          orient[0] = 1;
      }
    return 1;
  }


  int MeshTopology :: GetElementEdgeOrientation (int elnr, int locedgenr) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);        
    
    auto el = mesh->VolumeElement (ei);
    auto eledges = MeshTopology::GetEdges (el.GetType());    

    int k = locedgenr;
    PointIndices<2> edge(el[eledges[k][0]], el[eledges[k][1]]);
    int edgedir = (edge[0] > edge[1]);
    return edgedir;
  }

  
  int MeshTopology :: GetElementFaceOrientation (int elnr, int locfacenr) const
  {
    ElementIndex ei = IndexBASE<ElementIndex>() +(elnr-1);        
    auto el = mesh->VolumeElement (ei);
    
    auto elfaces = MeshTopology::GetFaces (el.GetType());

    int j = locfacenr;
    if (elfaces[j][3] < 0)
      { // triangle
        PointIndices<4> face(el[elfaces[j][0]], el[elfaces[j][1]], 
                     el[elfaces[j][2]], PointIndex::INVALID );
        
        int facedir = 0;
        if (face[0] > face[1])
          { swap (face[0], face[1]); facedir += 1; }
        if (face[1] > face[2])
          { swap (face[1], face[2]); facedir += 2; }
        if (face[0] > face[1])
          { swap (face[0], face[1]); facedir += 4; }

        return facedir;
      }
    else
      {
        // quad
        // int facenum;
        PointIndices<4> face4(el[elfaces[j][0]], el[elfaces[j][1]],
                      el[elfaces[j][2]], el[elfaces[j][3]]);
        
        int facedir = 0;
        if (min2 (face4[0], face4[1]) > 
            min2 (face4[3], face4[2])) 
          {  // z - flip
            facedir += 1; 
            swap (face4[0], face4[3]);
            swap (face4[1], face4[2]);
          }
        if (min2 (face4[0], face4[3]) >
            min2 (face4[1], face4[2])) 
          {  // x - flip
            facedir += 2; 
            swap (face4[0], face4[1]);
            swap (face4[2], face4[3]);
          }
        if (face4[1] > face4[3])
          {  // diagonal flip
            facedir += 4; 
            swap (face4[1], face4[3]);
          }
        
        return facedir;
      }
  }        
    

  
  int MeshTopology :: GetSurfaceElementEdgeOrientation (int elnr, int locedgenr) const
  {
    const Element2dRef & el = (*mesh)[SurfaceElementIndex::FromNr1(elnr)];
    auto eledges = MeshTopology::GetEdges (el.GetType());    

    int k = locedgenr;
    PointIndices<2> edge(el[eledges[k][0]], el[eledges[k][1]]);
    int edgedir = (edge[0] > edge[1]);
    return edgedir;
  }
  
  int MeshTopology :: GetSurfaceElementFaceOrientation2 (int elnr) const
  {
    const Element2dRef & el = (*mesh)[SurfaceElementIndex::FromNr1(elnr)];
    
    auto elfaces = MeshTopology::GetFaces (el.GetType());

    int j = 0;
    if (elfaces[j][3] < 0)
      { // triangle
        PointIndices<4> face(el[elfaces[j][0]], el[elfaces[j][1]], 
                     el[elfaces[j][2]], PointIndex(PointIndex::INVALID));
        
        int facedir = 0;
        if (face[0] > face[1])
          { swap (face[0], face[1]); facedir += 1; }
        if (face[1] > face[2])
          { swap (face[1], face[2]); facedir += 2; }
        if (face[0] > face[1])
          { swap (face[0], face[1]); facedir += 4; }

        return facedir;
      }
    else
      {
        // quad
        // int facenum;
        PointIndices<4> face4(el[elfaces[j][0]], el[elfaces[j][1]],
                      el[elfaces[j][2]], el[elfaces[j][3]]);
        
        int facedir = 0;
        if (min2 (face4[0], face4[1]) > 
            min2 (face4[3], face4[2])) 
          {  // z - flip
            facedir += 1; 
            swap (face4[0], face4[3]);
            swap (face4[1], face4[2]);
          }
        if (min2 (face4[0], face4[3]) >
            min2 (face4[1], face4[2])) 
          {  // x - flip
            facedir += 2; 
            swap (face4[0], face4[1]);
            swap (face4[2], face4[3]);
          }
        if (face4[1] > face4[3])
          {  // diagonal flip
            facedir += 4; 
            swap (face4[1], face4[3]);
          }
        
        return facedir;
      }
  }

  void MeshTopology :: GetSegmentEdge (int segnr, int & enr, int & orient) const
  {
    enr = segedges[SegmentIndex::FromNr1(segnr)].Nr1();
    orient = GetSegmentEdgeOrientation(segnr);
  }

  
  int MeshTopology :: GetSegmentEdgeOrientation (int elnr) const
  {
    const Segment & el = (*mesh)[SegmentIndex::FromNr1(elnr)];
    auto eledges = MeshTopology::GetEdges (el.GetType());    

    int k = 0;
    PointIndices<2> edge(el[eledges[k][0]], el[eledges[k][1]]);
    int edgedir = (edge[0] > edge[1]);
    return edgedir;
  }


  
  void MeshTopology :: GetFaceVertices (int fnr, Array<int> & vertices) const
  {
    vertices.SetSize(4);
    for (int i = 0; i < 4; i++)
      vertices[i] = face2vert[FaceIndex::FromNr1(fnr)][i].Nr1();
    if (vertices[3] == 0)
      vertices.SetSize(3);
  }

  void MeshTopology :: GetFaceVertices (int fnr, int * vertices) const
  {
    for (int i = 0; i <= 3; i++)
      vertices[i] = face2vert[FaceIndex::FromNr1(fnr)][i].Nr1();
  }





  void MeshTopology :: GetFaceEdges (int fnr, Array<int> & fedges, bool withorientation) const
  {
    // ArrayMem<int,4> pi(4);
    // ArrayMem<int,12> eledges;
  
    fedges.SetSize (0);
    // GetFaceVertices(fnr, pi);
    auto pi = GetFaceVertices(FaceIndex::FromNr1(fnr));
    
    // Sort Edges according to global vertex numbers 
    // e1 = fmax, f2 
    // e2 = fmax, f1 
    // e3 = op e1(f2,f3) 
    // e4 = op e2(f1,f3) 

    /*  ArrayMem<int,4> fp; 
        fp[0] = pi[0]; 
        for(int k=1;k<pi.Size();k++) 
        if(fp[k]>fp[0]) swap(fp[k],fp[0]); 
  
        fp[1] = fp[0]+ */ 
  

    //  GetVertexElements (pi[0], els);
    FlatArray<const ElementIndex> els = GetVertexElements (pi[0]);

    // find one element having all vertices of the face
    for (int i = 0; i < els.Size(); i++)
      {
        auto el = (*mesh)[els[i]];
        int nref_faces = GetNFaces (el.GetType());
        auto ref_faces = GetFaces (el.GetType());
        int nfa_ref_edges = GetNEdges (GetFaceType0(FaceIndex::FromNr1(fnr)));
      
        int cntv = 0,fa=-1; 
        for(int m=0;m<nref_faces;m++)
          { 
            cntv=0;
            for(int j=0;j<nfa_ref_edges && ref_faces[m][j] >= 0;j++)
              for(int k=0;k<pi.Size();k++)
                {
                  if(el[ref_faces[m][j]] == pi[k])
                    cntv++;
                }
            if (cntv == pi.Size())
              {
                fa=m;
                break;
              }
          }
     
        if(fa>=0)
          {
            auto fa_ref_edges = GetEdges (GetFaceType0(FaceIndex::FromNr1(fnr))); 
            fedges.SetSize(nfa_ref_edges);
            // GetElementEdges (els[i]+1, eledges);
            auto eledges = GetEdges (els[i]);
          
            for (int j = 0; j < eledges.Size(); j++)
              {
                // int vi1, vi2;
                // GetEdgeVertices (eledges[j]+1, vi1, vi2);
                auto [vi1, vi2] = GetEdgeVertices(eledges[j]);
            
                bool has1 = 0;
                bool has2 = 0;
                for (int k = 0; k < pi.Size(); k++)
                  {
                    if (vi1 == pi[k]) has1 = 1;
                    if (vi2 == pi[k]) has2 = 1;
                  
                  }
              
                if (has1 && has2) // eledges[j] is on face 
                  {
                    // fedges.Append (eledges[j]);
                    for(int k=0;k<nfa_ref_edges;k++)
                      {
                        PointIndex w1 = el[ref_faces[fa][fa_ref_edges[k][0]]]; 
                        PointIndex w2 = el[ref_faces[fa][fa_ref_edges[k][1]]]; 

                        if(withorientation)
                          {
                            if(w1==vi1 && w2==vi2)
                              fedges[k] = eledges[j].Nr1();
                            if(w1==vi2 && w2==vi1)
                              fedges[k] = -eledges[j].Nr0()+1;
                          }
                        else
                          if((w1==vi1 && w2==vi2) || (w1==vi2 && w2==vi1))
                            fedges[k] = eledges[j].Nr1();
                      }
                  }
              }
          
            // *testout << " Face " << fnr << endl; 
            // *testout << " GetFaceEdges " << fedges << endl;
          
            return;
          }
      }   
    SurfaceElementIndex surfel = GetFace2SurfaceElement(FaceIndex::FromNr1(fnr));
    
    if (surfel.IsValid())
      {
        // GetSurfaceElementEdges (surfel, fedges);
        auto hedges = GetEdges (surfel);
        fedges.SetSize(hedges.Size());
        for (int i : Range(hedges))
          fedges[i]=hedges[i].Nr1();
        return;
      }
  }





  EdgeIndex MeshTopology :: GetVerticesEdge ( PointIndex v1, PointIndex v2 ) const
  {
    /*
    if (vert2element.Size() > 0)
      {      
        auto elements_v1 = GetVertexElements ( v1 );
        // int edv1, edv2;
        
        for ( int i = 0; i < elements_v1.Size(); i++ )
          {
            // GetElementEdges( elements_v1[i]+1, elementedges );
            auto elementedges = GetEdges(ElementIndex(elements_v1[i]));
            for ( int ed = 0; ed < elementedges.Size(); ed ++)
              {
                // GetEdgeVertices( elementedges[ed]+1, edv1, edv2 );
                auto [edv1,edv2] = GetEdgeVertices (elementedges[ed]);
                if ( ( edv1 == v1 && edv2 == v2 ) || ( edv1 == v2 && edv2 == v1 ) )
                  return elementedges[ed];
              }
          }
      }
    */
    
    if (vert2element.Size() > 0)
      for (auto ei : GetVertexElements ( v1 ))
        for (auto ed : GetEdges(ei))
          {
            auto [edv1,edv2] = GetEdgeVertices (ed);
            if ( ( edv1 == v1 && edv2 == v2 ) || ( edv1 == v2 && edv2 == v1 ) )
              return ed;
          }

 
    if (vert2surfelement.Size() > 0)
      for (auto sei : GetVertexSurfaceElements ( v1 ))
        for (auto ed : GetEdges(sei))
          {
            auto [edv1,edv2] = GetEdgeVertices (ed);
            if ( ( edv1 == v1 && edv2 == v2 ) || ( edv1 == v2 && edv2 == v1 ) )
              return ed;
          }

    return EdgeIndex::INVALID;
  }



  void MeshTopology :: 
  GetSegmentVolumeElements ( int segnr, Array<ElementIndex> & volels ) const
  {
    /*
    int v1, v2;
    // GetEdgeVertices ( GetSegmentEdge (segnr), v1, v2 );
    GetEdgeVertices ( GetEdge (segnr-1)+1, v1, v2 );
    */
    auto [v1,v2] = GetEdgeVertices ( GetEdge (SegmentIndex::FromNr1(segnr)) );
    auto volels1 = GetVertexElements ( v1 );
    auto volels2 = GetVertexElements ( v2 );
    volels.SetSize(0);

    for ( auto volel1 : volels1 )
      if ( volels2.Contains( volel1 ) )
        volels.Append ( volel1 );
  }

  void MeshTopology :: 
  GetSegmentSurfaceElements (int segnr, Array<SurfaceElementIndex> & els) const
  {
    // int v1, v2;
    // GetEdgeVertices ( GetSegmentEdge (segnr), v1, v2 );
    // GetEdgeVertices ( GetEdge (segnr-1)+1, v1, v2 );
    auto [v1,v2] = GetEdgeVertices ( GetEdge (SegmentIndex::FromNr1(segnr)) );
    auto els1 = GetVertexSurfaceElements ( v1 );
    auto els2 = GetVertexSurfaceElements ( v2 );
    els.SetSize(0);

    for ( auto el1 : els1 )
      if ( els2.Contains( el1 ) )
        els.Append ( el1 );
  }




}
