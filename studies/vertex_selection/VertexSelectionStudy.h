#ifndef STUDIES_VERTEXSELECTIONSTUDY_H
#define STUDIES_VERTEXSELECTIONSTUDY_H
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace VertexSelectionStudy
{
  // Offline only: indices refer to the original v2 candidate arrays.
  struct Choices
  {
    int eligible = 0, highest = -1, closest = -1;
    int highestTies = 0, closestTies = 0, within6 = 0;
  };

  inline Choices choose(const std::vector<double>& z,
                        const std::vector<unsigned int>& n, double mbd)
  {
    if (z.size() != n.size()) throw std::invalid_argument("candidate sizes");
    Choices c;
    if (!std::isfinite(mbd) || std::abs(mbd) > 10.) return c;
    for (std::size_t j = 0; j < z.size(); ++j)
    {
      if (!std::isfinite(z[j]) || std::abs(z[j]) > 10.) continue;
      const int i = static_cast<int>(j);
      ++c.eligible;
      const double d = std::abs(z[i] - mbd);
      if (d <= 6.) ++c.within6;
      if (c.highest < 0 || n[i] > n[c.highest])
      {
        c.highest = i; c.highestTies = 1;
      }
      else if (n[i] == n[c.highest])
      {
        ++c.highestTies;
        if (z[i] < z[c.highest]) c.highest = i;
      }
      if (c.closest < 0 || d < std::abs(z[c.closest] - mbd))
      {
        c.closest = i; c.closestTies = 1;
      }
      else if (d == std::abs(z[c.closest] - mbd))
      {
        ++c.closestTies;
        if (z[i] < z[c.closest]) c.closest = i;
      }
    }
    return c;
  }

  inline bool passesDistance(double dz, double limit)
  {
    return std::isfinite(dz) && std::isfinite(limit) && limit >= 0.
        && std::abs(dz) <= limit;
  }

  // Common adjacent-bin pooling for both reference/method comparisons.
  // Inputs include flow bins. Require expected counts >= 5 in both tests.
  using Counts = std::vector<double>;
  struct Group { double ref = 0., a = 0., b = 0.; };
  inline std::vector<Group> pool(const Counts& ref, const Counts& a, const Counts& b)
  {
    if (ref.size() != a.size() || ref.size() != b.size())
      throw std::invalid_argument("histogram sizes");
    Group total;
    for (std::size_t i = 0; i < ref.size(); ++i)
    {
      total.ref += ref[i]; total.a += a[i]; total.b += b[i];
    }
    if (std::min({total.ref, total.a, total.b}) <= 0.) return {};
    auto adequate = [&](const Group& g)
    {
      auto pairOK = [](double x, double y, double nx, double ny)
      {
        return (x + y) * std::min(nx, ny) / (nx + ny) >= 5.;
      };
      return pairOK(g.ref, g.a, total.ref, total.a)
          && pairOK(g.ref, g.b, total.ref, total.b);
    };
    std::vector<Group> groups;
    Group g;
    for (std::size_t i = 0; i < ref.size(); ++i)
    {
      g.ref += ref[i]; g.a += a[i]; g.b += b[i];
      if (adequate(g)) { groups.push_back(g); g = {}; }
    }
    if (g.ref + g.a + g.b > 0.)
    {
      if (groups.empty()) groups.push_back(g);
      else
      {
        groups.back().ref += g.ref;
        groups.back().a += g.a;
        groups.back().b += g.b;
      }
    }
    if (groups.size() < 2 || !adequate(groups.front())) return {};
    return groups;
  }
}
#endif
