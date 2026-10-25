#pragma once

#include "lab1/types.hpp"
#include "lab1/config.hpp"
#include <array>
#include <utility>

namespace lab1 {

struct Mesh {
    int h,n=0,nx,ny; Config c; std::vector<Node> nodes;
    std::map<std::pair<long long,long long>,int> ids;
    std::vector<std::array<int,4>> nb;
    std::vector<Row> L; Vec source;
    std::pair<long long,long long> key(Point p)const;
    int add(Point p);
    Point intersection(Point p,int dx,int dy) const;
    Mesh(int step,const Config&config);
    double temperature(int i,const Vec&u)const;
    void writeMesh(const fs::path&dir)const;
};

} // namespace lab1
