#pragma once

#include <string>

namespace lab1 {

struct Config {
    std::string out="results",arc="zero",robin="cooling",prefix="lab1_N6";
    int end=100, plotTime=100; double dt=1, conductivity=50; bool substeps=true, plot=false;
    double sign() const { return robin=="cooling" ? -1.0 : 1.0; }
};

} // namespace lab1
