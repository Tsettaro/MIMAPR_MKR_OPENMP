#pragma once

#include "lab1/mesh.hpp"
#include <fstream>

namespace lab1 {

Vec run(const Mesh& m,const std::string& method,std::ofstream& stats);

} // namespace lab1
