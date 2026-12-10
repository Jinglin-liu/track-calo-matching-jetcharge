#ifndef VERTEXSELECTIONQACANDIDATES_H
#define VERTEXSELECTIONQACANDIDATES_H

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace VertexSelectionQAUtils
{
  // All finite crossing-0 vertices, in original map order.
  struct Candidate { double z; unsigned int ntracks; };
  struct Choices
  {
    int highest = -1, closest = -1, busiestNearMbd = -1;
    int nWithin6 = 0, nHighestTies = 0, nClosestTies = 0;
  };

  // Rank before the tracking-z cut, as in v22. For exactly equal z,
  // retain map order (v22 does not specify a secondary ordering).
  // Return indices into the original candidate arrays.
  inline Choices choose(const std::vector<Candidate>& candidates, double mbdZ)
  {
    Choices result;
    if (!std::isfinite(mbdZ) || std::abs(mbdZ) > 10.) return result;
    std::vector<int> order(candidates.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b)
    {
      return candidates[a].z < candidates[b].z;
    });
    for (int i : order)
    {
      const auto& v = candidates[i];
      const double distance = std::abs(v.z - mbdZ);
      if (result.highest < 0 || v.ntracks > candidates[result.highest].ntracks)
      {
        result.highest = i;
        result.nHighestTies = 1;
      }
      else if (v.ntracks == candidates[result.highest].ntracks)
        ++result.nHighestTies;
      const double bestDistance = result.closest < 0 ? 0.
          : std::abs(candidates[result.closest].z - mbdZ);
      if (result.closest < 0 || distance < bestDistance)
      {
        result.closest = i;
        result.nClosestTies = 1;
      }
      else if (distance == bestDistance)
        ++result.nClosestTies;
      if (distance <= 6.) ++result.nWithin6;
    }
    // v22: start at closest, replace only for strictly more tracks within
    // 6 cm. If none is within 6 cm, the closest fails the later distance cut.
    result.busiestNearMbd = result.closest;
    for (int i : order)
      if (std::abs(candidates[i].z - mbdZ) <= 6. &&
          candidates[i].ntracks > candidates[result.busiestNearMbd].ntracks)
        result.busiestNearMbd = i;
    return result;
  }

  // Winner-only cuts, no fallback. Unrestricted busiest (A) has no dz
  // requirement in v22; closest (B) and busiest-near-MBD (C) do.
  inline bool accepts(const Candidate& v, double mbdZ, bool requireDistance)
  {
    return std::isfinite(mbdZ) && std::abs(mbdZ) <= 10. &&
        v.ntracks > 0 && std::isfinite(v.z) && std::abs(v.z) <= 10. &&
        (!requireDistance || std::abs(v.z - mbdZ) <= 6.);
  }
}
#endif
