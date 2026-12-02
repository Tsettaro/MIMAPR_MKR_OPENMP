#pragma once

#include "types.hpp"

struct Mesh;

struct CSR {
    std::vector<int> ptr;
    std::vector<int> col;
    Vec val;

    explicit CSR(const std::vector<Row>& rows);
};

class DirectionalSweep {
public:
    DirectionalSweep(const Mesh& mesh, int axis);

    double solve(const Vec& previous, Vec& next) const;
    std::size_t nonzeros() const { return nonzeros_; }

private:
    struct Equation {
        int node;
        double lower;
        double diagonal;
        double upper;
        double inversePivot;
        double upperRatio;
    };

    struct Line {
        int lowerBoundary;
        int upperBoundary;
        std::vector<Equation> equations;
    };

    const Mesh& mesh_;
    std::vector<Line> lines_;
    std::size_t nonzeros_ = 0;
};
