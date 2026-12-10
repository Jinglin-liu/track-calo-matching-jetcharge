#include "../../module/VertexSelectionQACandidates.h"

#include <cassert>
#include <limits>

int main()
{
  using VertexSelectionQAUtils::Candidate;
  using VertexSelectionQAUtils::choose;

  auto c = choose({}, 0.);
  assert(c.highest == -1 && c.closest == -1 && c.nWithin6 == 0);
  c = choose({{1., 3}}, 0.);
  assert(c.highest == 0 && c.closest == 0 && c.nWithin6 == 1);

  // Busiest is far away; closest survives the 6 cm cut.
  c = choose({{7., 10}, {1., 2}, {5., 8}}, 0.);
  assert(c.highest == 0 && c.closest == 1 && c.highestWithin6 == 2);
  assert(c.nWithin6 == 2);

  // Exact distance and occupancy ties retain first input map order.
  c = choose({{-2., 4}, {2., 4}}, 0.);
  assert(c.highest == 0 && c.closest == 0 && c.nHighestTies == 2 && c.nClosestTies == 2);

  // Exact 6 cm fails; no candidate passes, even though both choices exist.
  c = choose({{6., 7}, {-7., 8}}, 0.);
  assert(c.highest == 1 && c.closest == 0 && c.nWithin6 == 0 && c.highestWithin6 == -1);

  // Missing or out-of-acceptance MBD must not define a nominal candidate.
  c = choose({{1., 1}}, std::numeric_limits<double>::quiet_NaN());
  assert(c.highest == -1 && c.closest == -1);
  c = choose({{1., 1}}, 10.);
  assert(c.highest == -1 && c.closest == -1);
}
