#ifndef TOPOLOGY
#define TOPOLOGY

/**************************************************************************/
/* File:   topology.hh                                                    */
/* Author: Joachim Schoeberl                                              */
/* Date:   27. Apr. 01                                                    */
/**************************************************************************/

/*
    Mesh topology
    (Elements, Faces, Edges, Vertices
*/

#include "meshtype.hpp"

namespace netgen
{
  class EdgeIndex : public Index<int,EdgeIndex,0>
  {
    typedef Index<int,EdgeIndex,0> TBase;
    friend class Index<int,EdgeIndex,0>;
    constexpr EdgeIndex (int ai) : TBase(ai) { }
  public:
    using TBase::TBase;
    operator int () const = delete;
    operator int & () = delete;
  };

  class FaceIndex : public Index<int,FaceIndex,0>
  {
    typedef Index<int,FaceIndex,0> TBase;
    friend class Index<int,FaceIndex,0>;
    constexpr FaceIndex (int ai) : TBase(ai) { }
  public:
    using TBase::TBase;
    operator int () const = delete;
    operator int & () = delete;
  };

  /*
    A table whose rows can grow and shrink one entry at a time: CSR with slack per row. A full row moves to the end
    of the data block with twice its capacity; the gaps it leaves are compacted when they reach half the block.
    Rows are read as FlatArrays, like the rows of a Table. Used for the vertex-to-element tables of the topology,
    which the local update after a bisection changes row by row (O(#changed elements) instead of O(N)).
  */
  template <typename T, typename TIndex>
  class GrowTable
  {
    struct Row { size_t first; int size, cap; };
    Array<Row, TIndex> rows;
    Array<T> data;
    size_t garbage = 0;

    void Move (TIndex i, int newcap)
    {
      size_t nfirst = data.Size();
      data.SetSize (nfirst + newcap);
      Row & r = rows[i];
      for (int j = 0; j < r.size; j++)
        data[nfirst+j] = data[r.first+j];
      garbage += r.cap;
      r.first = nfirst;
      r.cap = newcap;
    }
    void Compact ()
    {
      Array<T> ndata(data.Size()-garbage);
      size_t pos = 0;
      for (auto & r : rows)
        {
          for (int j = 0; j < r.size; j++)
            ndata[pos+j] = data[r.first+j];
          r.first = pos;
          pos += r.cap;
        }
      data = std::move(ndata);
      garbage = 0;
    }
    void MaybeCompact ()
    {
      if (garbage > 4096 && 2*garbage > data.Size()) Compact();
    }
  public:
    GrowTable () = default;
    GrowTable (GrowTable &&) = default;
    GrowTable & operator= (GrowTable &&) = default;

    /// copy a CSR table, with a little slack per row
    GrowTable & operator= (const Table<T,TIndex> & tab)
    {
      size_t n = tab.Size();
      rows.SetSize (n);
      Array<size_t> start(n);
      size_t tot = 0;
      for (size_t i = 0; i < n; i++)
        {
          start[i] = tot;
          tot += tab[IndexBASE<TIndex>()+i].Size() + 2;
        }
      data.SetSize (tot);
      garbage = 0;
      ParallelFor (n, [&] (size_t i)
        {
          TIndex ii = IndexBASE<TIndex>()+i;
          size_t pos = start[i];
          auto row = tab[ii];
          rows[ii] = { pos, int(row.Size()), int(row.Size())+2 };
          for (size_t j = 0; j < row.Size(); j++)
            data[pos+j] = row[j];
        });
      return *this;
    }

    size_t Size () const { return rows.Size(); }
    auto Range () const { return rows.Range(); }
    FlatArray<T> operator[] (TIndex i) const
    {
      const Row & r = rows[i];
      return FlatArray<T> (r.size, const_cast<T*>(data.Data()+r.first));
    }

    /// add empty rows up to size n (never shrinks)
    void SetMinSize (size_t n)
    {
      size_t old = rows.Size();
      if (n <= old) return;
      rows.SetSize (n);
      for (size_t i = old; i < n; i++)
        rows[IndexBASE<TIndex>()+i] = { data.Size(), 0, 0 };
    }

    /// append to row i
    void Add (TIndex i, T val)
    {
      if (rows[i].size == rows[i].cap) Move (i, 2*rows[i].cap+2);
      Row & r = rows[i];
      data[r.first + r.size++] = val;
      MaybeCompact();
    }
    /// insert into the sorted row i, keeping it sorted
    void AddSorted (TIndex i, T val)
    {
      if (rows[i].size == rows[i].cap) Move (i, 2*rows[i].cap+2);
      Row & r = rows[i];
      T * p = data.Data()+r.first;
      int j = r.size++;
      while (j > 0 && val < p[j-1]) { p[j] = p[j-1]; j--; }
      p[j] = val;
      MaybeCompact();
    }
    /// remove the first occurrence of val from row i, keeping the order of the others
    bool Remove (TIndex i, T val)
    {
      Row & r = rows[i];
      T * p = data.Data()+r.first;
      for (int j = 0; j < r.size; j++)
        if (p[j] == val)
          {
            for (int k = j+1; k < r.size; k++) p[k-1] = p[k];
            r.size--;
            return true;
          }
      return false;
    }
  };


class MeshTopology
{
  const Mesh * mesh;
  bool buildvertex2element;
  bool buildedges;
  bool buildfaces;
  bool build_parent_edges = false; // may be changed to default = false
  bool build_parent_faces = false; // may be changed to default = false
  static bool static_buildedges, static_buildfaces, static_buildvertex2element;

  Array<std::array<PointIndex,2>, EdgeIndex> edge2vert;
  Array<std::array<PointIndex,4>, FaceIndex> face2vert;

  // per-element edge/face numbers, width = max nedges/nfaces over the element types in the mesh
  // (6/4 for a tet mesh instead of the hex maximum 12/6); unused slots are INVALID
  DynStrideArray<void, TailList<EdgeIndex>, ElementIndex> edges;
  DynStrideArray<void, TailList<FaceIndex>, ElementIndex> faces;
  DynStrideArray<void, TailList<EdgeIndex>, SurfaceElementIndex> surfedges;
  
  Array<EdgeIndex,SegmentIndex> segedges;
  Array<FaceIndex,SurfaceElementIndex> surffaces;
  Array<IVec<2,ElementIndex>, SurfaceElementIndex> surf2volelement;
  Array<SurfaceElementIndex, FaceIndex> face2surfel;
  
  Array<SegmentIndex, EdgeIndex> edge2segment;
  GrowTable<ElementIndex, PointIndex> vert2element;
  GrowTable<SurfaceElementIndex, PointIndex> vert2surfelement;
  GrowTable<SegmentIndex,PointIndex> vert2segment;
  GrowTable<PointElementIndex,PointIndex> vert2pointelement;
  int timestamp;

  // for the local update: the edges and triangular faces by their LARGEST vertex, with their other vertices
  // stored in the row (a lookup scans one contiguous row). A new edge or face always contains a point newer than its
  // other vertices, so a row stops growing once its vertex exists; rows keyed by the smallest vertex would collect
  // every retired edge and face at the coarse vertices near a singularity. Built on the first local update, kept up
  // to date by it; a full Update() invalidates them.
  struct EdgeKey { PointIndex v0; EdgeIndex e; };
  struct FaceKey { PointIndex v0, v1; FaceIndex f; };
  GrowTable<EdgeKey, PointIndex> maxvert2edge;
  GrowTable<FaceKey, PointIndex> maxvert2face;
  bool maxvert_tables_valid = false;
public:
  /*
    What a local refinement (Refinement::Bisect) changed since the last Update(): the element slots before
    ne_old/nse_old/nseg_old that got new vertices (with their old vertices), the elements appended after them, and
    the points appended after np_old. Elements of other slots are unchanged. Tets, triangles and segments only.
    Update() then changes only the touched rows of the tables and appends the new edges and faces with the numbers
    the full update would give them (new edges and faces sorted by their vertices, after the old ones).
  */
  struct LocalChange
  {
    bool valid = false;
    size_t ne_old = 0, nse_old = 0, nseg_old = 0, np_old = 0;
    Array<ElementIndex> vol;                              // changed old slots, ascending
    Array<std::array<PointIndex,4>> vol_old;              // their vertices before
    Array<SurfaceElementIndex> surf;
    Array<std::array<PointIndex,3>> surf_old;
    Array<SegmentIndex> seg;
    Array<std::array<PointIndex,2>> seg_old;
  };
private:
  LocalChange pending;
  bool UpdateLocal ();
  void BuildMaxVertTables ();
public:
  /// can the next Update() be a local one (tables complete and up to date, no parent-edge/face tables)?
  DLL_HEADER bool LocalUpdatePossible () const;
  /// register a local change; the next Update() uses it (or rebuilds all, if the change does not fit)
  void SetLocalChange (LocalChange && lc) { pending = std::move(lc); pending.valid = true; }
  /// statistics: number of local and of full updates so far
  DLL_HEADER static size_t num_local_updates, num_full_updates;
public:
  MeshTopology () = default;
  MeshTopology (MeshTopology && top) = default;
  DLL_HEADER MeshTopology (const Mesh & amesh);
  DLL_HEADER ~MeshTopology ();
  MeshTopology & operator= (MeshTopology && top) = default;

  void SetBuildVertex2Element (bool bv2e) { buildvertex2element = bv2e; }  
  void SetBuildEdges (bool be) { buildedges = be; }
  void SetBuildFaces (bool bf) { buildfaces = bf; }
  void SetBuildParentEdges (bool bh) { build_parent_edges = bh; }
  void SetBuildParentFaces (bool bh) { build_parent_faces = bh; }

  DLL_HEADER void EnableTable (string name, bool set);
  static void EnableTableStatic (string name, bool set);

  bool HasEdges () const  { return buildedges; }
  /// the element tables have one row per element of the mesh
  DLL_HEADER bool MatchesElements () const;
  bool HasFaces () const  { return buildfaces; }
  bool HasParentEdges () const { return build_parent_edges; }
  bool HasParentFaces () const { return build_parent_faces; }

  void Update();
  bool NeedsUpdate() const;
  int GetTimeStamp() const { return timestamp; }


  size_t GetNEdges () const { return edge2vert.Size(); }
  size_t GetNFaces () const { return face2vert.Size(); }

  static inline short int GetNVertices (ELEMENT_TYPE et);
  static inline short int GetNPoints (ELEMENT_TYPE et);
  static inline short int GetNEdges (ELEMENT_TYPE et);
  static inline short int GetNFaces (ELEMENT_TYPE et);

  DLL_HEADER static const Point<3> * GetVertices (ELEMENT_TYPE et);
  /// local vertex numbers (0-based) of the edges / faces of an element type
  inline static FlatArray<const ELEMENT_EDGE> GetEdges (ELEMENT_TYPE et);
  inline static FlatArray<const ELEMENT_FACE> GetFaces (ELEMENT_TYPE et);

  [[deprecated("use GetEdge(SegmentIndex) instead")]]                    
  int GetSegmentEdge (int segnr) const { return segedges[IndexBASE<SegmentIndex>()+(segnr-1)].Nr1(); }
  
  EdgeIndex GetEdge (SegmentIndex segnr) const { return segedges[segnr]; }
  inline FlatArray<EdgeIndex> GetEdges (SegmentIndex segnr) const;

  [[deprecated("use GetEdge(SegmentIndex) instead")]]                      
  void GetSegmentEdge (int segnr, int & enr, int & orient) const;

  void GetElementFaces (int elnr, Array<int> & faces, bool withorientation) const;  

  // definition in meshclass.hpp 
  inline FlatArray<const EdgeIndex> GetEdges (ElementIndex elnr) const;
  inline FlatArray<const FaceIndex> GetFaces (ElementIndex elnr) const;    

  
  // [[deprecated("use GetElementEdge instead")]]                        
  void GetElementEdgeOrientations (int elnr, Array<int> & eorient) const;
  // [[deprecated("use GetElementEdge instead")]]                        
  void GetElementFaceOrientations (int elnr, Array<int> & forient) const;

  [[deprecated("use GetEdges (ElementIndex) -> FlatArray")]]                            
  int GetElementEdges (int elnr, int * edges, int * orient) const;

  // [[deprecated("use GetFaces (ElementIndex) -> FlatArray")]]                              
  int GetElementFaces (int elnr, int * faces, int * orient) const;

  // [[deprecated("use GetElementEdge instead")]]                      
  int GetElementEdgeOrientation (int elnr, int locedgenr) const; // old style
  // [[deprecated("use GetElementEdge instead")]]                        
  int GetElementFaceOrientation (int elnr, int locfacenr) const; // old style
  // [[deprecated("use GetElementEdge instead")]]                        
  int GetSurfaceElementEdgeOrientation (int elnr, int locedgenr) const; // old style
  // [[deprecated("use GetElementEdge instead")]]                        
  int GetSurfaceElementFaceOrientation2 (int elnr) const; // old style
  // [[deprecated("use GetElementEdge instead")]]                        
  int GetSegmentEdgeOrientation (int elnr) const; // old style
  
  // old style, 1-based
  DLL_HEADER void GetFaceVertices (int fnr, Array<int> & vertices) const;
  DLL_HEADER void GetFaceVertices (int fnr, int * vertices) const;
  auto GetFaceVertices (FaceIndex fnr) const
  { return FlatArray (face2vert[fnr][3].IsValid() ? 4 : 3, &face2vert[fnr][0]); }
  auto GetEdgeVertices (EdgeIndex enr) const { return std::array{edge2vert[enr][0], edge2vert[enr][1]}; }
  auto GetEdgeVerticesPtr (EdgeIndex enr) const { return &edge2vert[enr][0]; }
  auto GetFaceVerticesPtr (FaceIndex fnr) const { return &face2vert[fnr][0]; }
  // old style, 1-based
  DLL_HEADER void GetFaceEdges (int fnr, Array<int> & edges, bool withorientation = false) const;

  // ELEMENT_TYPE GetFaceType (int fnr) const
  // { return (!face2vert[fnr-1][3].IsValid()) ? TRIG : QUAD; }    
  ELEMENT_TYPE GetFaceType0 (FaceIndex fnr) const
  { return (!face2vert[fnr][3].IsValid()) ? TRIG : QUAD; }    

  // [[deprecated("orientation is outdated")]]                            
  int GetSurfaceElementFaceOrientation (int elnr) const;


  inline FlatArray<const EdgeIndex> GetEdges (SurfaceElementIndex elnr) const;
  inline FlatArray<FaceIndex> GetFaces (SurfaceElementIndex elnr) const;
  // { return FlatArray<EdgeIndex>(GetNEdges ( (*mesh)[elnr].GetType()), &surfedges[elnr][0]); }
  
  FaceIndex GetFace (SurfaceElementIndex elnr) const
  { return surffaces[elnr]; }

  int GetSurfaceElementEdges (int elnr, int * edges, int * orient) const;

  int GetNSurfedges() const {return surfedges.Size();}



  void GetSurface2VolumeElement (SurfaceElementIndex selnr, ElementIndex & elnr1, ElementIndex & elnr2) const
  { 
    elnr1 = surf2volelement[selnr][0];
    elnr2 = surf2volelement[selnr][1];
  }

  IVec<2,ElementIndex> GetSurface2VolumeElement (SurfaceElementIndex sei) const
  {
    return surf2volelement[sei];
  }

  SurfaceElementIndex GetFace2SurfaceElement (FaceIndex fnr) const { return face2surfel[fnr]; }

  SegmentIndex GetSegmentOfEdge (EdgeIndex edgenr) const { return edge2segment[edgenr]; }

  
  FlatArray<const ElementIndex> GetVertexElements (PointIndex vnr) const
  { return vert2element[vnr]; }

  const auto & GetVertexSurfaceElements( ) const { return vert2surfelement; }
  
  FlatArray<SurfaceElementIndex> GetVertexSurfaceElements(PointIndex vnr) const
  { return vert2surfelement[vnr]; }

  FlatArray<SegmentIndex> GetVertexSegments (PointIndex vnr) const
  { return vert2segment[vnr]; }

  FlatArray<PointElementIndex> GetVertexPointElements (PointIndex vnr) const
  { return vert2pointelement[vnr]; }
  
  DLL_HEADER EdgeIndex GetVerticesEdge ( PointIndex v1, PointIndex v2) const;
  void GetSegmentVolumeElements ( int segnr, Array<ElementIndex> & els ) const;
  void GetSegmentSurfaceElements ( int segnr, Array<SurfaceElementIndex> & els ) const;

  // Call this before Update() to discard old edges/faces (e.g. after Compress)
  void ClearEdges() { edge2vert.SetSize0(); }
  void ClearFaces() { face2vert.SetSize0(); }

  DLL_HEADER bool HasCanonicalNumbering () const;
  FlatArray<const std::array<PointIndex,2>, EdgeIndex> GetEdge2Vert () const { return edge2vert; }
  FlatArray<const std::array<PointIndex,4>, FaceIndex> GetFace2Vert () const { return face2vert; }
  DLL_HEADER void DoArchive (Archive & ar);
  void SetNumbering (Array<std::array<PointIndex,2>, EdgeIndex> && e2v,
                     Array<std::array<PointIndex,4>, FaceIndex> && f2v)
  {
    edge2vert = std::move(e2v);
    face2vert = std::move(f2v);
    timestamp = -1;
  }

private:
  Array<std::tuple<int, std::array<EdgeIndex,3>>, EdgeIndex> parent_edges;
  void BuildParentEdges ();

  Array<std::tuple<int, std::array<FaceIndex,4>>, FaceIndex> parent_faces;
  void BuildParentFaces ();
public:
  auto GetParentEdges (EdgeIndex enr) const { return parent_edges[enr]; }
  auto GetParentFaces (FaceIndex fnr) const { return parent_faces[fnr]; }
};










inline short int MeshTopology :: GetNVertices (ELEMENT_TYPE et)
{
  return element_info::nv[et];
}


inline short int MeshTopology :: GetNPoints (ELEMENT_TYPE et)
{
  return element_info::np[et];
}



inline short int MeshTopology :: GetNEdges (ELEMENT_TYPE et)
{
  return element_info::nedges[et];
}


inline short int MeshTopology :: GetNFaces (ELEMENT_TYPE et)
{
  return element_info::nfaces[et];
}






inline FlatArray<const ELEMENT_EDGE> MeshTopology :: GetEdges (ELEMENT_TYPE et)
{
  return element_info::Edges (et);
}

inline FlatArray<const ELEMENT_FACE> MeshTopology :: GetFaces (ELEMENT_TYPE et)
{
  return element_info::Faces (et);
}


}

#endif
