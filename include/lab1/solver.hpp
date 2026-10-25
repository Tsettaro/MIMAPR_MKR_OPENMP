#pragma once

#include "lab1/types.hpp"

namespace lab1 {

struct CSR {
    std::vector<int> ptr,col; Vec val,diag;
    explicit CSR(const std::vector<Row>& rows);
    Vec mul(const Vec& x) const;
};

double dot(const Vec& a,const Vec& b);
double norm(const Vec& a);
int solve(const CSR& A,const Vec& b,Vec& x,double& residual);

} // namespace lab1
