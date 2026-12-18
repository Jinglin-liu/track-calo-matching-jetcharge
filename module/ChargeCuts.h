#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

namespace ChargeCuts
{
  inline bool c0(bool member, int crossing, float xy, float z, int in, int mv,
                 int tp, float quality, float pt)
  {
    return member && crossing == 0 && std::abs(xy) <= .5f && std::abs(z) <= .2f &&
           in >= 1 && mv >= 2 && tp >= 25 && quality < 10 && pt > .5f;
  }

  inline bool jet(float pt, float eta, float em, float ih, float oh, bool fractions)
  {
    return pt >= 10 && std::abs(eta) <= .7f &&
           (!fractions || (em > .1f && em < .9f && std::isfinite(ih) &&
                           ih < .5f && oh > .1f && oh < .9f));
  }

  using Keys = std::vector<std::uint64_t>;
  // Sorted unique silicon keys. Link transitively before picking winners.
  inline std::vector<int> clean(const std::vector<int>& pass,
                                const std::vector<unsigned>& ids,
                                const std::vector<Keys>& keys,
                                const std::vector<float>& quality)
  {
    std::vector<int> parent(pass.size()), best(pass.size(), -1), keep(pass.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int i) {
      while (parent[i] != i) i = parent[i];
      return i;
    };
    for (int i = 0; i < int(pass.size()); ++i) if (pass[i])
      for (int j = 0; j < i; ++j) if (pass[j])
      {
        int shared = 0;
        for (auto key : keys[i])
          if (std::binary_search(keys[j].begin(), keys[j].end(), key) && ++shared == 2) break;
        if (ids[i] == ids[j] || shared >= 2) parent[root(i)] = root(j);
      }
    for (int i = 0; i < int(pass.size()); ++i) if (pass[i])
    {
      int& winner = best[root(i)];
      if (winner < 0 || quality[i] < quality[winner]) winner = i;
    }
    for (int i : best) if (i >= 0) keep[i] = 1;
    return keep;
  }
}
