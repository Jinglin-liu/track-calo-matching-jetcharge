#pragma once
#include <array>
namespace Run25QA {
inline constexpr std::array<double,4> kappa{.3,.5,.7,1.};
inline constexpr std::array<double,7> edges{10,15,20,25,30,40,60};
inline constexpr double tolerance=1.e-5;
inline constexpr const char* version="Run25QA-v1";
}
