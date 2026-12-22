#pragma once
#include "JetChargeAnalysisConfig.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace Run25QA {
struct Moments {
  double fraction=0, leading=0;
  int count=0;
  std::array<double,kappa.size()> q{};
  void add(double pt, int sign, double jetPt) {
    const double z=pt/jetPt;
    ++count;
    fraction+=z;
    leading=std::max(leading,z);
    for(size_t k=0;k<q.size();++k) q[k]+=sign*std::pow(z,kappa[k]);
  }
};
inline int nearest(float eta,float phi,const std::vector<float>& je,
                   const std::vector<float>& jp,const std::vector<int>& pass,double radius) {
  int best=-1;
  for(size_t j=0;j<pass.size();++j) if(pass[j]) {
    double d=std::hypot(eta-je[j],std::remainder(phi-jp[j],2*std::acos(-1.)));
    if(d<radius) { best=int(j); radius=d; }
  }
  return best;
}
}
