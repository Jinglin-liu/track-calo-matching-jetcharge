#ifndef TRACKVERTEXMEMBERSHIP_H
#define TRACKVERTEXMEMBERSHIP_H

#include <globalvertex/SvtxVertex.h>

#include <cstddef>
#include <unordered_set>

// Read track-to-vertex association from SvtxVertex's track-key list.
// Do not use SvtxTrack::get_vertex_id(): GlobalVertexReco can reassign it.
class TrackVertexMembership
{
 public:
  explicit TrackVertexMembership(const SvtxVertex* vertex)
    : m_available(vertex != nullptr)
  {
    if (!vertex) return;
    m_trackIds.reserve(vertex->size_tracks());
    for (auto it = vertex->begin_tracks(); it != vertex->end_tracks(); ++it)
      m_trackIds.insert(*it);
  }

  bool available() const { return m_available; }
  bool contains(unsigned int trackKey) const
  {
    return m_trackIds.count(trackKey) != 0;
  }
  std::size_t size() const { return m_trackIds.size(); }

 private:
  bool m_available = false;
  std::unordered_set<unsigned int> m_trackIds;
};

#endif  // TRACKVERTEXMEMBERSHIP_H
