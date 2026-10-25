#pragma once

#include <filesystem>
#include <vector>
#include <map>

namespace lab1 {

namespace fs=std::filesystem;
using Vec=std::vector<double>;
using Row=std::map<int,double>;
constexpr double eps=1e-8;
constexpr double holeX=155.0, holeY=255.0, holeRadius=50.0;
struct Point { double x,y; };
struct Node { Point p; int kind; double nx,ny; Row weights; double value=0; };
// kind: 0 interior, 1 prescribed temperature (100 by default), 2 insulation,
// 3 Robin, 4 fixed zero temperature (reference arc_bound=4).

} // namespace lab1
