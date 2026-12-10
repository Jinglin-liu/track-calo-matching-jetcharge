#include "../../module/VertexSelectionQACandidates.h"
#include "VertexSelectionStudy.h"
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

  // Offline z-first ranking (the v2 production tests above remain unchanged).
  using VertexSelectionStudy::passesDistance;
  auto z = VertexSelectionStudy::choose({11., 5.}, {10, 2}, 10.);
  assert(z.eligible == 1 && z.highest == 1 && z.closest == 1);
  z = VertexSelectionStudy::choose({10.1, -10.1}, {4, 5}, 0.);
  assert(z.eligible == 0 && z.highest == -1 && z.closest == -1);
  z = VertexSelectionStudy::choose({-10., 4., 10.}, {100, 4, 10}, 10.);
  assert(z.eligible == 3 && z.highest == 0 && z.closest == 2 && z.within6 == 2);
  assert(!passesDistance(-20., 6.) && passesDistance(-20., 20.));
  assert(passesDistance(-6., 6.) && !passesDistance(6.001, 6.));
  assert(!passesDistance(0., -1.) && !passesDistance(std::numeric_limits<double>::quiet_NaN(), 6.));
  z = VertexSelectionStudy::choose({2., -2., -2., 15.}, {3, 3, 3, 30}, 0.);
  assert(z.highest == 1 && z.closest == 1 && z.highestTies == 3 && z.closestTies == 3);
  z = VertexSelectionStudy::choose({0., 1.}, {0, 5}, 0.);
  assert(z.highest == 1 && z.closest == 0); // nonempty veto is after ranking
  z = VertexSelectionStudy::choose({std::numeric_limits<double>::quiet_NaN(), 1.}, {100, 2}, 0.);
  assert(z.eligible == 1 && z.highest == 1);
  z = VertexSelectionStudy::choose({1.}, {1}, 10.01);
  assert(z.eligible == 0);
  auto groups = VertexSelectionStudy::pool({1, 9, 20, 1}, {0, 10, 20, 1}, {2, 8, 20, 1});
  assert(groups.size() == 2 && groups[0].ref == 10 && groups[1].ref == 21);
  assert(groups[0].a == 10 && groups[1].b == 21);
  assert(VertexSelectionStudy::pool({1, 0}, {0, 1}, {1, 0}).empty());
  assert(VertexSelectionStudy::pool({10, 10}, {0, 0}, {10, 10}).empty());
}
