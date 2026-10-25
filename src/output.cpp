#include "lab1/output.hpp"
#include <iomanip>
#include <cmath>
#include <stdexcept>

namespace lab1 {

std::ofstream output(const fs::path& p) {
    std::ofstream f(p); if(!f) throw std::runtime_error("Cannot write: "+p.string());
    f.exceptions(std::ios::badbit|std::ios::failbit); f<<std::setprecision(15); return f;
}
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
void outline(const fs::path&dir) {
    auto f=output(dir/"outline.dat");f<<"0 0\n500 0\n500 250\n";
    const double pi=std::acos(-1.0);
    for(int i=0;i<=180;++i){double a=pi*i/360;f<<350+150*std::cos(a)<<' '<<250+150*std::sin(a)<<'\n';}
    f<<"0 400\n0 0\n\n";
    for(int i=0;i<=360;++i){double a=pi*i/180;f<<holeX+holeRadius*std::cos(a)<<' '<<holeY+holeRadius*std::sin(a)<<'\n';}
}

} // namespace lab1
