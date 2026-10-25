#pragma once

#include "lab1/types.hpp"
#include "lab1/config.hpp"

namespace lab1 {

bool fixedTemperature(int kind);
bool inside(Point p);
Node classify(Point p,const Config& c);

} // namespace lab1
