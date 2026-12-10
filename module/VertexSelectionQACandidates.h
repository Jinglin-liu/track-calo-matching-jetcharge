#ifndef VERTEXSELECTIONQACANDIDATES_H
#define VERTEXSELECTIONQACANDIDATES_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace VertexSelectionQAUtils
{
  // Input order is SvtxVertexMap iteration order, as in VertexSelection.
  // Only finite crossing-0 candidates with |z| < 10 cm enter this helper.
  struct Candidate
  {
    double z;
    unsigned int ntracks;
  };

  struct Choices
  {
    int highest = -1;
    int closest = -1;
    int highestWithin6 = -1;
    int nWithin6 = 0;
    int nHighestTies = 0;
    int nClosestTies = 0;
  };

  // Rank the same candidate set twice BEFORE applying the MBD-distance cut.
  // Strict comparisons retain the first map entry on an exact tie, matching
  // the baseline's closest-vertex behavior and avoiding correlated tie-breaking.
  inline Choices choose(const std::vector<Candidate>& candidates, double mbdZ)
  {
    Choices result;
    if (!std::isfinite(mbdZ) || std::abs(mbdZ) >= 10.) return result;
    double closestDistance = 0.;
    for (std::size_t i = 0; i < candidates.size(); ++i)
    {
      const auto& v = candidates[i];
      const int index = static_cast<int>(i);
      const double distance = std::abs(v.z - mbdZ);
      if (result.highest < 0 || v.ntracks > candidates[result.highest].ntracks)
      {
        result.highest = index;
        result.nHighestTies = 1;
      }
      else if (v.ntracks == candidates[result.highest].ntracks)
      {
        ++result.nHighestTies;
      }
      if (result.closest < 0 || distance < closestDistance)
      {
        result.closest = index;
        closestDistance = distance;
        result.nClosestTies = 1;
      }
      else if (distance == closestDistance)
      {
        ++result.nClosestTies;
      }
      // A third, optional comparison: busiest among vertices within 6 cm.
      if (distance < 6.)
      {
        ++result.nWithin6;
        if (result.highestWithin6 < 0 ||
            v.ntracks > candidates[result.highestWithin6].ntracks)
          result.highestWithin6 = index;
      }
    }
    return result;
  }
}

#endif
