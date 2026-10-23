// Laboratory 1, N=6. C++17, no numerical third-party dependencies.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
namespace fs=std::filesystem;
using Vec=std::vector<double>;
using Row=std::map<int,double>;
constexpr double eps=1e-8;
constexpr double holeX=155.0, holeY=255.0, holeRadius=50.0;
struct Point { double x,y; };
struct Node { Point p; int kind; double nx,ny; Row weights; double value=0; };
// kind: 0 interior, 1 prescribed temperature (100 by default), 2 insulation,
// 3 Robin, 4 fixed zero temperature (reference arc_bound=4).
bool fixedTemperature(int kind) { return kind==1 || kind==4; }
struct Config {
    std::string out="results",arc="zero",robin="cooling",prefix="lab1_N6";
    int end=100, plotTime=100; double dt=1, conductivity=50; bool substeps=true, plot=false;
    double sign() const { return robin=="cooling" ? -1.0 : 1.0; }
};
std::ofstream output(const fs::path& p) {
    std::ofstream f(p); if(!f) throw std::runtime_error("Cannot write: "+p.string());
    f.exceptions(std::ios::badbit|std::ios::failbit); f<<std::setprecision(15); return f;
}
bool inside(Point p) {
    if(p.x < -eps || p.y < -eps || p.x>500+eps || p.y>400+eps) return false;
    if(p.x>350 && p.y>250 && std::hypot(p.x-350,p.y-250)>150+eps) return false;
    return std::hypot(p.x-holeX,p.y-holeY)>=50-eps;
}
Node classify(Point p,const Config& c) {
    Node b{p,0,0,0,{},0};
    if(!inside(p)) { b.kind=-1; return b; }
    // N=6: left/right heated; top/bottom cooled; hole insulated.
    // Heating has priority at the corners shared with other boundary types.
    if(std::abs(p.x)<eps || (std::abs(p.x-500)<eps && p.y<=250+eps)) {
        b.kind=1; b.value=100; b.nx=p.x<250?-1:1; return b;
    }
    double r=std::hypot(p.x-holeX,p.y-holeY);
    if(std::abs(r-holeRadius)<eps) {
        b.kind=2; b.nx=(holeX-p.x)/holeRadius; b.ny=(holeY-p.y)/holeRadius;
    }
    else if(std::abs(p.y)<eps) { b.kind=3; b.ny=-1; }
    else if(std::abs(p.y-400)<eps && p.x<=350+eps) { b.kind=3; b.ny=1; }
    else if(p.x>=350-eps && p.y>=250-eps && std::abs(std::hypot(p.x-350,p.y-250)-150)<eps) {
        b.kind=c.arc=="zero"?4:(c.arc=="heat"?1:(c.arc=="insulated"?2:3));
        b.nx=(p.x-350)/150; b.ny=(p.y-250)/150; b.value=b.kind==1?100:0;
    }
    return b;
}
struct CSR {
    std::vector<int> ptr,col; Vec val,diag;
    explicit CSR(const std::vector<Row>& rows) {
        ptr.push_back(0); diag.resize(rows.size());
        for(size_t i=0;i<rows.size();++i) {
            for(auto [j,v]:rows[i]) if(std::abs(v)>1e-15) {
                col.push_back(j); val.push_back(v); if(j==int(i)) diag[i]=v;
            }
            ptr.push_back(int(col.size()));
        }
    }
    Vec mul(const Vec& x) const {
        Vec y(x.size(),0);
        for(size_t i=0;i<x.size();++i) for(int k=ptr[i];k<ptr[i+1];++k) y[i]+=val[k]*x[col[k]];
        return y;
    }
};
double dot(const Vec&a,const Vec&b) { return std::inner_product(a.begin(),a.end(),b.begin(),0.0); }
double norm(const Vec&a) { return std::sqrt(dot(a,a)); }
// Jacobi-preconditioned BiCGSTAB, with true residual check at convergence.
int solve(const CSR&A,const Vec&b,Vec&x,double& residual) {
    Vec ax=A.mul(x),r(b.size()),r0,p(b.size(),0),v(b.size(),0),s(b.size()),z(b.size()),q(b.size());
    for(size_t i=0;i<b.size();++i) r[i]=b[i]-ax[i];
    r0=r; double rhoOld=1,alpha=1,omega=1;
    double scale=std::max(1.0,norm(b));
    auto check=[&](){Vec a=A.mul(x); for(size_t i=0;i<b.size();++i)a[i]-=b[i]; residual=norm(a)/scale;return residual<1e-10;};
    if(check()) return 0;
    for(int it=1;it<=5000;++it) {
        double rho=dot(r0,r);
        if(std::abs(rho)<1e-290) throw std::runtime_error("BiCGSTAB rho breakdown");
        double beta=(rho/rhoOld)*(alpha/omega);
        for(size_t i=0;i<b.size();++i) {p[i]=r[i]+beta*(p[i]-omega*v[i]);z[i]=p[i]/A.diag[i];}
        v=A.mul(z); double den=dot(r0,v);
        if(std::abs(den)<1e-290) throw std::runtime_error("BiCGSTAB alpha breakdown");
        alpha=rho/den;
        for(size_t i=0;i<b.size();++i)s[i]=r[i]-alpha*v[i];
        if(norm(s)/scale<1e-11) {
            for(size_t i=0;i<b.size();++i)x[i]+=alpha*z[i];
            if(check())return it;
            throw std::runtime_error("BiCGSTAB true residual too large");
        }
        for(size_t i=0;i<b.size();++i)q[i]=s[i]/A.diag[i];
        Vec t=A.mul(q); double tt=dot(t,t);
        if(tt<1e-290)throw std::runtime_error("BiCGSTAB t breakdown");
        omega=dot(t,s)/tt;
        for(size_t i=0;i<b.size();++i) {x[i]+=alpha*z[i]+omega*q[i];r[i]=s[i]-omega*t[i];}
        if(norm(r)/scale<1e-11 && check())return it;
        if(std::abs(omega)<1e-290)throw std::runtime_error("BiCGSTAB omega breakdown");
        rhoOld=rho;
    }
    throw std::runtime_error("BiCGSTAB did not converge");
}
struct Mesh {
    int h,n=0,nx,ny; Config c; std::vector<Node> nodes;
    std::map<std::pair<long long,long long>,int> ids;
    std::vector<std::array<int,4>> nb;
    std::vector<Row> L; Vec source;
    std::pair<long long,long long> key(Point p)const{return {std::llround(p.x*1e8),std::llround(p.y*1e8)};}
    int add(Point p) {
        auto k=key(p);auto it=ids.find(k);if(it!=ids.end())return it->second;
        int i=int(nodes.size());nodes.push_back(classify(p,c));ids[k]=i;return i;
    }
    Point intersection(Point p,int dx,int dy) const {
        std::vector<double> distances;
        auto candidate=[&](double d){
            if(d>eps && d<=h+eps) {
                Point q{p.x+d*dx,p.y+d*dy};Node b=classify(q,c);
                if(b.kind>0)distances.push_back(d);
            }
        };
        if(dx) {candidate((0-p.x)/dx);candidate((500-p.x)/dx);}
        if(dy) {candidate((0-p.y)/dy);candidate((400-p.y)/dy);}
        for(auto circle: {std::array<double,3>{holeX,holeY,holeRadius},std::array<double,3>{350,250,150}}) {
            double rx=p.x-circle[0],ry=p.y-circle[1];
            double b=rx*dx+ry*dy, d=b*b-(rx*rx+ry*ry-circle[2]*circle[2]);
            if(d>=-eps) {double root=std::sqrt(std::max(0.0,d));candidate(-b-root);candidate(-b+root);}
        }
        if(distances.empty())throw std::runtime_error("Missing boundary intersection");
        double d=*std::min_element(distances.begin(),distances.end());
        return {p.x+d*dx,p.y+d*dy};
    }
    Mesh(int step,const Config&config):h(step),nx(500/h+1),ny(400/h+1),c(config) {
        // Interior unknowns first. Exact grid/boundary intersections follow.
        for(int j=0;j<ny;++j)for(int i=0;i<nx;++i) {
            Point p{double(i*h),double(j*h)};
            if(classify(p,c).kind==0)add(p);
        }
        n=int(nodes.size());
        for(int j=0;j<ny;++j)for(int i=0;i<nx;++i) {
            Point p{double(i*h),double(j*h)};if(classify(p,c).kind>0)add(p);
        }
        nb.resize(n); int dx[4]={-1,1,0,0},dy[4]={0,0,-1,1};
        for(int i=0;i<n;++i)for(int k=0;k<4;++k) {
            Point p=nodes[i].p,q{p.x+dx[k]*h,p.y+dy[k]*h};
            if(classify(q,c).kind<0)q=intersection(p,dx[k],dy[k]);
            nb[i][k]=add(q);
        }
        for(size_t b=n;b<nodes.size();++b) {
            auto&node=nodes[b];if(fixedTemperature(node.kind))continue;
            std::vector<std::pair<double,int>> near;
            for(int i=0;i<n;++i) {
                double rx=nodes[i].p.x-node.p.x,ry=nodes[i].p.y-node.p.y;
                double d2=rx*rx+ry*ry;
                if(d2<=16.0*h*h && rx*node.nx+ry*node.ny < -eps)near.push_back({d2,i});
            }
            std::sort(near.begin(),near.end());if(near.size()>12)near.resize(12);
            if(near.size()<3)throw std::runtime_error("Insufficient boundary stencil");
            // Constrained affine least squares: T_i=a*(1+s*n.r_i)+b*t.r_i.
            // T_boundary=a, dT/dn=s*a. For insulation s=0.
            double sgn=node.kind==2?0:c.sign(), aa=0,ab=0,bb=0;
            for(auto [d2,i]:near) {
                double rx=nodes[i].p.x-node.p.x,ry=nodes[i].p.y-node.p.y;
                double u=1+sgn*(node.nx*rx+node.ny*ry),v=(-node.ny*rx+node.nx*ry)/h,w=1/d2;
                aa+=w*u*u;ab+=w*u*v;bb+=w*v*v;
            }
            double det=aa*bb-ab*ab;
            if(det<1e-20)throw std::runtime_error("Singular boundary reconstruction");
            for(auto [d2,i]:near) {
                double rx=nodes[i].p.x-node.p.x,ry=nodes[i].p.y-node.p.y;
                double u=1+sgn*(node.nx*rx+node.ny*ry),v=(-node.ny*rx+node.nx*ry)/h;
                node.weights[i]=(bb*u-ab*v)/(d2*det);
            }
        }
        L.resize(n);source.assign(n,0);
        for(int i=0;i<n;++i)for(int axis=0;axis<2;++axis) {
            int l=nb[i][axis*2],r=nb[i][axis*2+1];
            double a=std::hypot(nodes[l].p.x-nodes[i].p.x,nodes[l].p.y-nodes[i].p.y);
            double b=std::hypot(nodes[r].p.x-nodes[i].p.x,nodes[r].p.y-nodes[i].p.y);
            L[i][i]-=2/(a*b);
            auto insert=[&](int j,double coef) {
                if(j<n)L[i][j]+=coef;
                else if(fixedTemperature(nodes[j].kind))source[i]+=coef*nodes[j].value;
                else for(auto [k,w]:nodes[j].weights)L[i][k]+=coef*w;
            };
            insert(l,2/(a*(a+b)));insert(r,2/(b*(a+b)));
        }
        for(int i=0;i<n;++i) {
            source[i]*=c.conductivity;
            for(auto& kv:L[i])kv.second*=c.conductivity;
        }
    }
    double temperature(int i,const Vec&u)const {
        if(i<n)return u[i];
        if(fixedTemperature(nodes[i].kind))return nodes[i].value;
        double v=0;for(auto [j,w]:nodes[i].weights)v+=w*u[j];return v;
    }
    void writeMesh(const fs::path&dir)const {
        auto f=output(dir/("mesh_h"+std::to_string(h)+".txt"));f<<"# id x y kind nx ny\n";
        for(size_t i=0;i<nodes.size();++i) {auto&b=nodes[i];f<<i<<' '<<b.p.x<<' '<<b.p.y<<' '<<b.kind<<' '<<b.nx<<' '<<b.ny<<'\n';}
        auto a=output(dir/("operator_h"+std::to_string(h)+".mtx"));
        CSR csr(L);a<<"%%MatrixMarket matrix coordinate real general\n"<<n<<' '<<n<<' '<<csr.val.size()<<'\n';
        for(int i=0;i<n;++i)for(int k=csr.ptr[i];k<csr.ptr[i+1];++k)a<<i+1<<' '<<csr.col[k]+1<<' '<<csr.val[k]<<'\n';
    }
};
std::string stem(const Config&c,int h,const std::string&method){return c.prefix+"_"+method+"_h"+std::to_string(h);}
void writeGrid(std::ostream&f,const Mesh&m,const Vec&u) {
    for(int j=0;j<m.ny;++j) {
        for(int i=0;i<m.nx;++i) {
            Point p{double(i*m.h),double(j*m.h)};auto it=m.ids.find(m.key(p));
            f<<p.x<<' '<<p.y<<' ';
            if(it==m.ids.end())f<<"NaN\n";else f<<m.temperature(it->second,u)<<'\n';
        }f<<'\n';
    }
}
void writePlot(const Mesh&m,const Vec&u,const std::string&base,int time) {
    fs::path dir=m.c.out;auto f=output(dir/(base+"_map.dat"));
    writeGrid(f,m,u);
    auto g=output(dir/(base+".gp"));
    g<<"# Run from the directory containing this script.\nset encoding utf8\n"
     <<"set terminal pngcairo size 1200,950 enhanced font 'Sans,12'\n"
     <<"set output '"<<base<<".png'\nset title 'N=6, "<<base<<", t="<<time<<" s' noenhanced\n"
     <<"set xlabel 'x, mm'\nset ylabel 'y, mm'\nset cblabel 'T, deg C'\nset size ratio -1\n"
     <<"set xrange [0:500]\nset yrange [0:400]\nset cbrange [0:100]\n"
     <<"set palette defined (0 '#172b73', 0.25 '#157fbd', 0.5 '#42c6ac', 0.75 '#ffe375', 1 '#d92727')\n"
     <<"set datafile missing 'NaN'\nset pm3d map corners2color mean\nset pm3d explicit\nunset key\n"
     <<"splot '"<<base<<"_map.dat' using 1:2:3 with pm3d, 'outline.dat' using 1:2:(0) with lines lc rgb 'black' lw 1.5\n";
}
// One data block per simulated second; fixed axes and colors across all frames.
void writeAnimation(const Mesh&m,const std::string&base) {
    auto g=output(fs::path(m.c.out)/(base+"_animation.gp"));
    g<<"# Run from this directory. Override with -e 'fps=20' or -e 'live=1'.\n"
     <<"if (!exists('fps')) fps=10\nif (!exists('live')) live=0\n"
     <<"if (fps < 1 || fps > 100) { print 'fps must be 1..100'; exit error }\n"
     <<"set encoding utf8\n"
     <<"if (live) {\n set terminal qt size 1000,800 noenhanced\n} else {\n"
     <<" set terminal gif animate delay int(100.0/fps+0.5) loop 0 size 1000,800 noenhanced\n"
     <<" set output '"<<base<<"_animation.gif'\n}\n"
     <<"set xlabel 'x, mm'\nset ylabel 'y, mm'\nset cblabel 'T, deg C'\n"
     <<"set size ratio -1\nset xrange [0:500]\nset yrange [0:400]\nset zrange [0:100]\nset cbrange [0:100]\n"
     <<"set palette defined (0 '#172b73', 0.25 '#157fbd', 0.5 '#42c6ac', 0.75 '#ffe375', 1 '#d92727')\n"
     <<"set datafile missing 'NaN'\nset pm3d map corners2color mean\nset pm3d explicit\nunset key\n"
     <<"do for [frame=0:"<<int(std::llround(m.c.end/m.c.dt))<<"] {\n"
     <<" set title sprintf('N=6, "<<base<<", t=%g s', frame*"<<m.c.dt<<") noenhanced\n"
     <<" splot '"<<base<<"_frames.dat' index frame using 1:2:3 with pm3d, 'outline.dat' using 1:2:(0) with lines lc rgb 'black' lw 1.5\n"
     <<" if (live) { pause 1.0/fps }\n}\nif (!live) { unset output }\n";
}
void outline(const fs::path&dir) {
    auto f=output(dir/"outline.dat");f<<"0 0\n500 0\n500 250\n";
    const double pi=std::acos(-1.0);
    for(int i=0;i<=180;++i){double a=pi*i/360;f<<350+150*std::cos(a)<<' '<<250+150*std::sin(a)<<'\n';}
    f<<"0 400\n0 0\n\n";
    for(int i=0;i<=360;++i){double a=pi*i/180;f<<holeX+holeRadius*std::cos(a)<<' '<<holeY+holeRadius*std::sin(a)<<'\n';}
}
Vec run(const Mesh&m,const std::string&method,std::ofstream&stats) {
    auto start=std::chrono::steady_clock::now();auto&c=m.c;
    std::string base=stem(c,m.h,method);auto f=output(fs::path(c.out)/(base+".txt"));f<<"t x y T\n";
    auto frames=output(fs::path(c.out)/(base+"_frames.dat"));
    writeAnimation(m,base);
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
    for(int k=0;k<=steps;++k) {
        double time=k*c.dt;
        for(size_t i=0;i<m.nodes.size();++i) {
            double v=m.temperature(int(i),u);
            if(!std::isfinite(v) || std::abs(v)>1e100)throw std::runtime_error("Non-finite/divergent solution");
            f<<time<<' '<<m.nodes[i].p.x<<' '<<m.nodes[i].p.y<<' '<<v<<'\n';
        }
        frames<<"# t = "<<time<<" s\n";
        writeGrid(frames,m,u);frames<<'\n'; // Two blank lines separate gnuplot indices.
        if(std::abs(time-c.plotTime)<eps)writePlot(m,u,base,c.plotTime);
        if(k==steps)break;
        if(method=="explicit") {
            for(int s=0;s<sub;++s) {Vec du=l.mul(u);for(int i=0;i<m.n;++i)u[i]+=(c.dt/sub)*(du[i]+m.source[i]);}
        }else {
            Vec b=u;for(int i=0;i<m.n;++i)b[i]+=c.dt*m.source[i];
            double residual=0;int it=solve(a,b,u,residual);maxit=std::max(maxit,it);maxres=std::max(maxres,residual);
        }
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    auto [lo,hi]=std::minmax_element(u.begin(),u.end());
    stats<<m.h<<','<<method<<','<<m.n<<','<<m.nodes.size()-m.n<<','<<a.val.size()<<','<<sub<<','<<c.dt/sub<<','<<c.conductivity<<','<<negative<<','<<bound<<','<<maxit<<','<<maxres<<','<<*lo<<','<<*hi<<','<<seconds<<'\n';
    std::cout<<base<<": unknowns="<<m.n<<", nnz(A)="<<a.val.size()<<", substeps="<<sub<<", max residual="<<maxres<<", elapsed="<<seconds<<" s\n";
    return u;
}
// Comparison intentionally requires coincident coordinates, never hidden interpolation.
using Key=std::tuple<long long,long long,long long>;
std::map<Key,double> readTable(const std::string&path) {
    std::ifstream f(path);if(!f)throw std::runtime_error("Cannot read "+path);
    std::map<Key,double> data;std::string line;int number=0;
    while(std::getline(f,line)) {
        ++number;if(line.empty() || line[0]=='#')continue;
        std::replace(line.begin(),line.end(),';',' ');std::replace(line.begin(),line.end(),',',' ');
        std::istringstream s(line);double t,x,y,T;
        if(!(s>>t>>x>>y>>T)) {if(number==1 && line.find('t')!=std::string::npos)continue;throw std::runtime_error("Bad row in "+path+":"+std::to_string(number));}
        if(!std::isfinite(t)||!std::isfinite(x)||!std::isfinite(y)||!std::isfinite(T))throw std::runtime_error("Nonfinite table value");
        Key k{std::llround(t*1e6),std::llround(x*1e6),std::llround(y*1e6)};
        if(!data.emplace(k,T).second)throw std::runtime_error("Duplicate coordinates in "+path);
    }if(data.empty())throw std::runtime_error("Empty table "+path);return data;
}
void compare(const std::string&a,const std::string&b) {
    auto x=readTable(a),y=readTable(b);double sq=0,ma=0,bias=0;size_t matched=0;
    for(auto [k,v]:y){auto it=x.find(k);if(it==x.end())continue;double d=it->second-v;sq+=d*d;ma=std::max(ma,std::abs(d));bias+=d;++matched;}
    std::cout<<"Matched "<<matched<<" of "<<y.size()<<" reference rows.\n";
    if(matched!=y.size())throw std::runtime_error("Reference contains unmatched points/times. Export ANSYS at the same coordinates in mm, seconds, degrees C.");
    std::cout<<std::setprecision(12)<<"RMSE="<<std::sqrt(sq/matched)<<"; max_abs="<<ma<<"; bias="<<bias/matched<<" deg C\n";
}
void snapshot(const std::string&path,const std::string&out,int h,int time) {
    Config c;c.out=out;Mesh m(h,c);
    auto table=readTable(path);Vec u(m.n);
    for(int i=0;i<m.n;++i) {
        auto p=m.nodes[i].p;Key key{std::llround(time*1e6),std::llround(p.x*1e6),std::llround(p.y*1e6)};
        auto it=table.find(key);if(it==table.end())throw std::runtime_error("Snapshot lacks an interior point");u[i]=it->second;
    }
    // Preserve stored boundary temperatures, regardless of original boundary settings.
    for(size_t i=m.n;i<m.nodes.size();++i) {
        auto p=m.nodes[i].p;Key key{std::llround(time*1e6),std::llround(p.x*1e6),std::llround(p.y*1e6)};
        auto it=table.find(key);if(it==table.end())throw std::runtime_error("Snapshot lacks a boundary point");
        m.nodes[i].kind=1;m.nodes[i].value=it->second;
    }
    // writePlot uses temperature(); boundary values are handled there.
    fs::create_directories(out);outline(out);writePlot(m,u,"snapshot",time);
}
void help() {
    std::cout<<"Lab1 N=6. C++17.\n"
     <<"  lab1 [--plot] [--out results] [--time 0..100] [--prefix lab1_N6]\n"
     <<"       [--conductivity 50] [--robin cooling|literal]\n"
     <<"       [--arc zero|convection|heat|insulated] [--strict-step | --substeps]\n"
     <<"  lab1 --snapshot RESULTS.txt OUTDIR H TIME\n"
     <<"  lab1 --compare RESULTS.txt ANSYS.txt\n"
     <<"  lab1 --self-test\n"
     <<"Defaults: circle (155,255), R=50; left/right T=100; hole insulated.\n"
     <<"Top/bottom: dT/dn=-T; outer arc: T=0, matching reference type 4.\n"
     <<"lambda=50, c=rho=1. --conductivity 1 selects the assignment coefficient.\n"
     <<"Four calculations: h=5,10; output every 1 s through 100 s.\n"
     <<"Implicit Euler dt=1 s. Explicit Euler uses automatic internal substeps.\n"
     <<"--strict-step refuses subcycling if the requested 1 s step is too large.\n"
     <<"Use --plot for PNG snapshots and animated GIFs (all 101 time steps).\n";
}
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
int main(int argc,char**argv)try {
    std::string first=argc>1?argv[1]:"";
    if(first=="--help"){help();return 0;}
    if(first=="--self-test"){selfTest();return 0;}
    if(first=="--compare"){if(argc!=4)throw std::runtime_error("--compare requires two files");compare(argv[2],argv[3]);return 0;}
    if(first=="--snapshot") {if(argc!=6)throw std::runtime_error("--snapshot requires FILE OUTDIR H TIME");int h=std::stoi(argv[4]),time=std::stoi(argv[5]);if((h!=5&&h!=10)||time<0||time>100)throw std::runtime_error("Invalid snapshot h/time");snapshot(argv[2],argv[3],h,time);return 0;}
    Config c;
    for(int i=1;i<argc;++i) {
        std::string opt=argv[i];if(opt=="--strict-step"){c.substeps=false;continue;}if(opt=="--plot"){c.plot=true;continue;}if(opt=="--substeps"){c.substeps=true;continue;}
        if(i+1==argc)throw std::runtime_error("Missing option value: "+opt);
        std::string v=argv[++i];
        if(opt=="--conductivity") {
            size_t used=0;c.conductivity=std::stod(v,&used);
            if(used!=v.size() || !std::isfinite(c.conductivity) || c.conductivity<=0)
                throw std::runtime_error("--conductivity must be a finite positive number");
        }
        else if(opt=="--robin")c.robin=v;else if(opt=="--arc")c.arc=v;else if(opt=="--out")c.out=v;
        else if(opt=="--time")c.plotTime=std::stoi(v);else if(opt=="--prefix")c.prefix=v;else throw std::runtime_error("Unknown option "+opt);
    }
    if(c.robin!="cooling"&&c.robin!="literal")throw std::runtime_error("Specify --robin cooling or literal");
    if(c.arc!="zero"&&c.arc!="convection"&&c.arc!="heat"&&c.arc!="insulated")throw std::runtime_error("Specify --arc zero, convection, heat or insulated");
    if(c.plotTime<0||c.plotTime>100)throw std::runtime_error("--time must be 0..100");
    if(c.prefix.empty()||c.prefix.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)throw std::runtime_error("Prefix must contain ASCII letters, digits, _ or -");
    if(c.robin=="literal")std::cerr<<"WARNING: literal +T Robin condition is not passive cooling; h=5,10 does not resolve its 1 mm boundary scale.\n";
    fs::create_directories(c.out);outline(c.out);
    auto settings=output(fs::path(c.out)/"settings.txt");
    settings<<"N=6\nhole=circle (155,255), R=50 mm\nouter fillet=(350,250), R=150 mm\n"
        <<"lambda="<<c.conductivity<<"; c=rho=1\ninitial interior T=0\nheated left/right T=100\nhole insulated\n"
        <<"robin="<<c.robin<<"; dT/dn="<<c.sign()<<"*T\narc="<<c.arc<<"\noutput_dt=1 s\nimplicit_dt=1 s\nexplicit_dt=see statistics.csv\nend=100 s\nsubsteps_allowed="<<c.substeps<<'\n';
    auto stats=output(fs::path(c.out)/"statistics.csv");stats<<"h,method,unknowns,boundary_nodes,nnz_A,substeps,internal_dt,conductivity,negative_offdiagonals,L_inf,max_iterations,max_relative_residual,interior_min_final,interior_max_final,seconds_including_IO\n";
    for(int h:{5,10}) {Mesh m(h,c);m.writeMesh(c.out);Vec e=run(m,"explicit",stats),im=run(m,"implicit",stats);double ma=0,sq=0;
        for(int i=0;i<m.n;++i){double d=e[i]-im[i];ma=std::max(ma,std::abs(d));sq+=d*d;}
        std::cout<<"h="<<h<<": explicit vs implicit at 100 s: max="<<ma<<", RMS="<<std::sqrt(sq/m.n)<<" deg C\n";
    }
    if(c.plot) {
        auto old=fs::current_path();fs::current_path(c.out);
        for(int h:{5,10})for(const std::string method:{"explicit","implicit"}) {
            for(const std::string suffix:{".gp","_animation.gp"}) {
                std::string cmd="gnuplot "+stem(c,h,method)+suffix;
                if(std::system(cmd.c_str())!=0){fs::current_path(old);throw std::runtime_error("gnuplot failed; numerical results have been saved");}
            }
        }
        fs::current_path(old);
    }
    return 0;
}catch(const std::exception&e){std::cerr<<"ERROR: "<<e.what()<<'\n';return 1;}
