#include "lab1/simulation.hpp"
#include "lab1/solver.hpp"
#include "lab1/output.hpp"
#include "lab1/timing.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace lab1 {

Vec run(const Mesh&m,const std::string&method,std::ofstream&stats) {
    auto start=std::chrono::steady_clock::now();auto&c=m.c;
    std::string base=stem(c,m.h,method);auto f=output(fs::path(c.out)/(base+".txt"));f<<"t x y T\n";
    CSR l(m.L);std::vector<Row> ar=m.L;
    for(int i=0;i<m.n;++i){for(auto&kv:ar[i])kv.second*=-c.dt;ar[i][i]+=1;}
    CSR a(ar);Vec u(m.n,0);int maxit=0;double maxres=0;
    double bound=0;int negative=0;
    for(int i=0;i<m.n;++i){double row=0;for(auto [j,v]:m.L[i]){row+=std::abs(v);if(j!=i && v < -1e-12)++negative;}bound=std::max(bound,row);}
    // For monotone dissipative L, dt <= 2/||L||_infinity is sufficient.
    // For non-monotone stencils this is a conservative scale, not a proof.
    int sub=1;
    if(method=="explicit" && c.dt*bound>1.8) {
        if(!c.substeps)throw std::runtime_error("Explicit dt=1 exceeds conservative cut-cell limit; use --substeps (documented internal subcycling)");
        double requested=std::ceil(c.dt*bound/1.8);
        if(!std::isfinite(requested) || requested>1000000)
            throw std::runtime_error("Required explicit substeps exceed the supported limit");
        sub=int(requested);
    }
    if(method=="explicit" && sub>1)
        std::cout<<base<<": explicit internal dt="<<c.dt/sub<<" s ("<<sub
                 <<" substeps per saved second)\n";
    int steps=int(std::llround(c.end/c.dt));
    std::vector<Vec> history;
    history.reserve(steps+1);
    for(int k=0;k<=steps;++k) {
        history.push_back(u);
        if(k==steps)break;
        if(method=="explicit") {
            Vec next(u.size());
            {
                // One team for all substeps. Time steps remain ordered.
                ForTimer timer;
#ifdef _OPENMP
#pragma omp parallel
#endif
                {
                    for(int step=0;step<sub;++step) {
                        const Vec& previous=(step%2==0)?u:next;
                        Vec& current=(step%2==0)?next:u;
#ifdef _OPENMP
#pragma omp for
#endif
                        for(int i=0;i<m.n;++i) {
                            double du=0;
                            for(int j=l.ptr[i];j<l.ptr[i+1];++j)
                                du+=l.val[j]*previous[l.col[j]];
                            current[i]=previous[i]+(c.dt/sub)*(du+m.source[i]);
                        }
                        // Implicit omp-for barrier: next step may read current.
                    }
                }
            }
            if(sub%2!=0) u.swap(next);
        }else {
            Vec b=u;{
        ForTimer timer;
        for(int i=0;i<m.n;++i)b[i]+=c.dt*m.source[i];
    }
            double residual=0;int it=solve(a,b,u,residual);maxit=std::max(maxit,it);maxres=std::max(maxres,residual);
        }
    }
    for(int k=0;k<=steps;++k) {
        double time=k*c.dt;
        const Vec& saved=history[k];
        for(size_t i=0;i<m.nodes.size();++i) {
            double v=m.temperature(int(i),saved);
            if(!std::isfinite(v) || std::abs(v)>1e100)throw std::runtime_error("Non-finite/divergent solution");
            f<<time<<' '<<m.nodes[i].p.x<<' '<<m.nodes[i].p.y<<' '<<v<<'\n';
        }
        if(std::abs(time-c.plotTime)<eps)writePlot(m,saved,base,c.plotTime);
    }
    f.close();
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    auto [lo,hi]=std::minmax_element(u.begin(),u.end());
    stats<<m.h<<','<<method<<','<<m.n<<','<<m.nodes.size()-m.n<<','<<a.val.size()<<','<<sub<<','<<c.dt/sub<<','<<c.conductivity<<','<<negative<<','<<bound<<','<<maxit<<','<<maxres<<','<<*lo<<','<<*hi<<','<<seconds<<'\n';
    std::cout<<base<<": unknowns="<<m.n<<", nnz(A)="<<a.val.size()<<", substeps="<<sub<<", max residual="<<maxres<<", elapsed="<<seconds<<" s\n";
    return u;
}

} // namespace lab1
