#include "../../module/VertexSelectionQACandidates.h"
#include <cassert>
#include <limits>

int main()
{
  using VertexSelectionQAUtils::choose;
  using VertexSelectionQAUtils::accepts;
  auto c = choose({}, 0.);
  assert(c.highest == -1 && c.closest == -1 && c.busiestNearMbd == -1);
  c = choose({{1., 3}}, 0.);
  assert(c.highest == 0 && c.closest == 0 && c.busiestNearMbd == 0);
  // Rank outside-z candidates; reject the winner without fallback.
  c = choose({{11., 10}, {5., 2}}, 8.);
  assert(c.highest == 0 && c.closest == 1 && c.busiestNearMbd == 0);
  assert(!accepts({11., 10}, 8., false) && accepts({5., 2}, 8., true));
  // Sorted z tie, closest preference in C, and equal-z map order.
  c = choose({{2., 4}, {-2., 4}}, 0.);
  assert(c.highest == 1 && c.closest == 1 && c.nHighestTies == 2 && c.nClosestTies == 2);
  c = choose({{5., 8}, {1., 8}}, 5.);
  assert(c.highest == 1 && c.closest == 0 && c.busiestNearMbd == 0);
  c = choose({{1., 4}, {1., 4}}, 0.);
  assert(c.highest == 0 && c.closest == 0);
  // Inclusive boundaries and no near candidate.
  c = choose({{6., 7}, {-7., 8}}, 0.);
  assert(c.highest == 1 && c.closest == 0 && c.nWithin6 == 1 && c.busiestNearMbd == 0);
  c = choose({{7., 2}, {8., 10}}, 0.);
  assert(c.nWithin6 == 0 && c.busiestNearMbd == c.closest);
  assert(!accepts({7., 2}, 0., true) && accepts({7., 2}, 0., false));
  assert(accepts({10., 1}, 4., true) && accepts({-10., 1}, -4., true));
  assert(accepts({10., 1}, 10., true));
  assert(!accepts({10.01, 1}, 10., true) && !accepts({6.01, 1}, 0., true));
  // Zero occupancy rejected only after choice.
  c = choose({{0., 0}, {2., 5}}, 0.);
  assert(c.closest == 0 && c.highest == 1 && c.busiestNearMbd == 1);
  assert(!accepts({0., 0}, 0., true) && accepts({2., 5}, 0., true));
  c = choose({{1., 1}}, std::numeric_limits<double>::quiet_NaN());
  assert(c.highest == -1 && c.closest == -1);
  c = choose({{10., 1}}, 10.);
  assert(c.closest == 0);
  c = choose({{1., 1}}, 10.01);
  assert(c.highest == -1 && c.closest == -1);
}
