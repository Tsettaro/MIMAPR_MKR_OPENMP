#include "lab1/solver.hpp"
#include "lab1/timing.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace lab1 {

CSR::CSR(const std::vector<Row>& rows) {
        ptr.push_back(0); diag.resize(rows.size());
        for(size_t i=0;i<rows.size();++i) {
            for(auto [j,v]:rows[i]) if(std::abs(v)>1e-15) {
                col.push_back(j); val.push_back(v); if(j==int(i)) diag[i]=v;
            }
            ptr.push_back(int(col.size()));
        }
    }

Vec CSR::mul(const Vec& x) const {
        Vec y(x.size(),0);
        {
            ForTimer timer;
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for(size_t i=0;i<x.size();++i)
                for(int k=ptr[i];k<ptr[i+1];++k) y[i]+=val[k]*x[col[k]];
        }
        return y;
    }

double dot(const Vec&a,const Vec&b) {
    double sum=0;
    {
        ForTimer timer;
        for(size_t i=0;i<a.size();++i) sum+=a[i]*b[i];
    }
    return sum;
}
double norm(const Vec&a) { return std::sqrt(dot(a,a)); }
// Jacobi-preconditioned BiCGSTAB, with true residual check at convergence.
int solve(const CSR&A,const Vec&b,Vec&x,double& residual) {
    Vec ax=A.mul(x),r(b.size()),r0,p(b.size(),0),v(b.size(),0),s(b.size()),z(b.size()),q(b.size());
    {
        ForTimer timer;
        for(size_t i=0;i<b.size();++i) r[i]=b[i]-ax[i];
    }
    r0=r; double rhoOld=1,alpha=1,omega=1;
    double scale=std::max(1.0,norm(b));
    auto check=[&]() {
        Vec a=A.mul(x);
        {
            ForTimer timer;
            for(size_t i=0;i<b.size();++i) a[i]-=b[i];
        }
        residual=norm(a)/scale;
        return residual<1e-10;
    };
    if(check()) return 0;
    for(int it=1;it<=5000;++it) {
        double rho=dot(r0,r);
        if(std::abs(rho)<1e-290) throw std::runtime_error("BiCGSTAB rho breakdown");
        double beta=(rho/rhoOld)*(alpha/omega);
        {
            ForTimer timer;
        for(size_t i=0;i<b.size();++i) {p[i]=r[i]+beta*(p[i]-omega*v[i]);z[i]=p[i]/A.diag[i];}
    }
        v=A.mul(z); double den=dot(r0,v);
        if(std::abs(den)<1e-290) throw std::runtime_error("BiCGSTAB alpha breakdown");
        alpha=rho/den;
        {
            ForTimer timer;
        for(size_t i=0;i<b.size();++i)s[i]=r[i]-alpha*v[i];
    }
        if(norm(s)/scale<1e-11) {
            {
                ForTimer timer;
        for(size_t i=0;i<b.size();++i)x[i]+=alpha*z[i];
    }
            if(check())return it;
            throw std::runtime_error("BiCGSTAB true residual too large");
        }
        {
            ForTimer timer;
        for(size_t i=0;i<b.size();++i)q[i]=s[i]/A.diag[i];
    }
        Vec t=A.mul(q); double tt=dot(t,t);
        if(tt<1e-290)throw std::runtime_error("BiCGSTAB t breakdown");
        omega=dot(t,s)/tt;
        {
            ForTimer timer;
        for(size_t i=0;i<b.size();++i) {x[i]+=alpha*z[i]+omega*q[i];r[i]=s[i]-omega*t[i];}
    }
        if(norm(r)/scale<1e-11 && check())return it;
        if(std::abs(omega)<1e-290)throw std::runtime_error("BiCGSTAB omega breakdown");
        rhoOld=rho;
    }
    throw std::runtime_error("BiCGSTAB did not converge");
}

} // namespace lab1
