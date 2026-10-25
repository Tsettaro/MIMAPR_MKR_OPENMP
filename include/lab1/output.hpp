#pragma once

#include "lab1/mesh.hpp"
#include <fstream>
#include <ostream>

namespace lab1 {

std::ofstream output(const fs::path& path);
std::string stem(const Config& c,int h,const std::string& method);
void writeGrid(std::ostream& f,const Mesh& m,const Vec& u);
void writePlot(const Mesh& m,const Vec& u,const std::string& base,int time);
void outline(const fs::path& dir);

} // namespace lab1
