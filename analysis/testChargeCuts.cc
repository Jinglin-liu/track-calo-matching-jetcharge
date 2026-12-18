#include "../module/ChargeCuts.h"
#include <cassert>
int main()
{
  using namespace ChargeCuts;
  assert(c0(true,0,.5f,-.2f,1,2,25,9,.51f));
  assert(!c0(true,0,0,0,1,2,25,10,1));
  assert(!c0(true,0,0,0,1,2,25,9,.5f));
  assert(!c0(false,0,0,0,1,2,25,9,1));
  assert(!c0(true,0,NAN,0,1,2,25,9,1));
  assert(jet(10,.7f,.3f,.2f,.5f,true));
  assert(!jet(10,.7f,.1f,.2f,.7f,true));
  assert(!jet(9,0,.3f,.2f,.5f,false));
  auto kept=clean({1,1,1,1,1,0},{1,2,3,4,4,1},
    {{1,2},{1,2,3,4},{3,4},{5},{6},{}},{5,3,1,2,2,0});
  assert((kept==std::vector<int>{0,0,1,1,0,0}));
}
