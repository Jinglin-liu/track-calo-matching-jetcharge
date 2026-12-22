#include "JetChargeObservables.h"
#include <cassert>
int main() {
  using namespace Run25QA;
  Moments m;
  assert(m.count==0 && m.q[3]==0);
  m.add(5,1,20);
  for(size_t i=0;i<4;++i) assert(std::abs(m.q[i]-std::pow(.25,kappa[i]))<1e-12);
  m.add(5,-1,20);
  assert(m.q[3]==0 && m.fraction==.5 && m.leading==.25 && m.count==2);
  assert(nearest(0,3.13,{0,0},{2.9,-3.13},{1,1},.4)==1);
  assert(nearest(0,0,{0,0},{0,.2},{0,1},.4)==1);
  assert(nearest(0,0,{0},{.4f},{1},.4f)==-1);
  assert(nearest(0,0,{0,0},{0,0},{1,1},.4)==0);
}
