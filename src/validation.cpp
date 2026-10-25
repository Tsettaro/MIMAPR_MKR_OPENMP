#include "lab1/validation.hpp"
#include "lab1/geometry.hpp"
#include "lab1/mesh.hpp"
#include "lab1/solver.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace lab1 {

void selfTest() {
    Config c;
    if(classify({0,200},c).kind!=1 || classify({500,100},c).kind!=1
       || classify({200,0},c).kind!=3 || classify({200,400},c).kind!=3
       || classify({holeX+holeRadius,holeY},c).kind!=2
       || inside({holeX,holeY}) || !inside({355,155})
       || classify({440,370},c).kind!=4)
        throw std::runtime_error("N=6 geometry/boundary test");
    for(int h:{5,10}) {
        Mesh m(h,c);
        for(int i=0;i<m.n;++i)if(classify(m.nodes[i].p,c).kind!=0)throw std::runtime_error("Interior classification");
        for(size_t b=m.n;b<m.nodes.size();++b) {
            auto&n=m.nodes[b];if(fixedTemperature(n.kind))continue;
            // Exact recovery of an affine field satisfying the imposed normal condition.
            double s=n.kind==2?0:c.sign(),a=2.3,tangent=0.17,got=0;
            for(auto [i,w]:n.weights) {double rx=m.nodes[i].p.x-n.p.x,ry=m.nodes[i].p.y-n.p.y;got+=w*(a*(1+s*(rx*n.nx+ry*n.ny))+tangent*(-rx*n.ny+ry*n.nx));}
            if(std::abs(got-a)>1e-9)throw std::runtime_error("Boundary consistency test");
        }
        // Interior nonuniform second derivative: Laplacian(x^2+y^2)=4.
        for(int i=0;i<m.n;++i) {
            double lap=0;auto p=m.nodes[i].p;
            for(int axis=0;axis<2;++axis){auto l=m.nodes[m.nb[i][2*axis]].p,r=m.nodes[m.nb[i][2*axis+1]].p;
                double a=std::hypot(l.x-p.x,l.y-p.y),b=std::hypot(r.x-p.x,r.y-p.y);
                lap+=2*((l.x*l.x+l.y*l.y)/(a*(a+b))-(p.x*p.x+p.y*p.y)/(a*b)+(r.x*r.x+r.y*r.y)/(b*(a+b)));}
            if(std::abs(lap-4)>1e-7)throw std::runtime_error("Laplacian consistency test");
        }
    }
    std::vector<Row> rows={{{0,4},{1,-1}},{{0,-2},{1,5}}};CSR a(rows);Vec exact{3,-2},b=a.mul(exact),x(2);double residual;
    solve(a,b,x,residual);if(std::abs(x[0]-3)+std::abs(x[1]+2)>1e-9)throw std::runtime_error("Solver test");
    std::cout<<"PASS: geometry, affine boundary reconstruction, nonuniform Laplacian, nonsymmetric solver.\n";
}

} // namespace lab1
