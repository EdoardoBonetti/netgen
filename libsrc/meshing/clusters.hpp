#ifndef NETGEN_CLUSTERS_HPP
#define NETGEN_CLUSTERS_HPP

/**************************************************************************/
/* File:   clusers.hh                                                     */
/* Author: Joachim Schoeberl                                              */
/* Date:   28. Apr. 01                                                    */
/**************************************************************************/

/*
  Anisotropic clusters

  nodes, edges, faces, elements
*/

#include "meshclass.hpp"

namespace netgen
{

class AnisotropicClusters
{
  const Mesh & mesh;

  int nv, ned, nfa, ne;

  // connected nodes, nodes = vertices, edges, faces, elements
  Array<int> cluster_reps;
  // topology timestamp the clusters were computed for: the clusters depend
  // only on the topology (and the elements it was built from), so a second
  // Update() with an unchanged topology is a no-op
  int topo_timestamp = -1;
  // the clusters are built on first use after a topology change (Update() only marks them stale): an adaptive
  // loop refines many times and rarely asks for clusters, and the build costs O(N)
  std::atomic<bool> stale{true};
  std::mutex build_mutex;
  void Build();
  void EnsureBuilt() const
  {
    if (stale.load(std::memory_order_acquire))
      const_cast<AnisotropicClusters*>(this)->Build();
  }

public:
  AnisotropicClusters (const Mesh & amesh);
  ~AnisotropicClusters();

  void Update();

  int GetVertexRepresentant (int vnr) const
  { EnsureBuilt(); return cluster_reps[vnr-1]; }
  int GetEdgeRepresentant (int ednr) const
  { EnsureBuilt(); return cluster_reps[nv+ednr-1]; }
  int GetFaceRepresentant (int fnr) const
  { EnsureBuilt(); return cluster_reps[nv+ned+fnr-1]; }
  int GetElementRepresentant (int enr) const
  { EnsureBuilt(); return cluster_reps[nv+ned+nfa+enr-1]; }
};
} // namespace netgen
#endif // NETGEN_CLUSTERS_HPP
