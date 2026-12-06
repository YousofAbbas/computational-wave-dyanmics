#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <vector>

constexpr int N=81, stride=N*N;
constexpr double dx=2.0/(N-1), dt=.01, c=0.85, r2=c*c*dt*dt/(dx*dx);
static_assert(3*r2<=1);
using Field=std::vector<float>;

void solve(bool absorbing) {
    const char* mode=absorbing?"sponge":"fixed";
    Field u(N*stride),old(u.size()),next(u.size()),loss(u.size());
    for(int z=1; z<N-1; ++z) for(int y=1; y<N-1; ++y) for(int x=1; x<N-1; ++x){
        int p=z*stride+y*N+x;
        double a=x*dx-1,b=y*dx-1,d=z*dx-1;
        u[p]=std::exp(-(a*a+b*b+d*d)/.032);
        int edge=std::min({x,y,z,N-1-x,N-1-y,N-1-z});
        double ramp=std::max(0.,1-edge/12.);
        loss[p]=absorbing?dt*30*ramp*ramp:0;
    }
    auto lap=[&](int p){return u[p-1]+u[p+1]+u[p-N]+u[p+N]+u[p-stride]+u[p+stride]-6*u[p];};
    // Backward Taylor step for zero initial velocity.
    for(int z=1;z<N-1;++z) for(int y=1;y<N-1;++y) for(int x=1;x<N-1;++x){
        int p=z*stride+y*N+x;
        old[p]=u[p]+.5*r2*lap(p);
    }
    for(int step=0;step<=300;++step){
        if(step%5==0){
            char path[80];std::snprintf(path,sizeof(path),"output/%s-%03d.bin",mode,step);
            std::ofstream out(path,std::ios::binary);
            out.exceptions(std::ios::failbit|std::ios::badbit);
            out.write(reinterpret_cast<const char*>(u.data()),u.size()*sizeof(float));
        }
        if(step==300) break;
        for(int z=1;z<N-1;++z) for(int y=1;y<N-1;++y) for(int x=1;x<N-1;++x){
            int p=z*stride+y*N+x;
            next[p]=(2*u[p]-(1-loss[p])*old[p]+r2*lap(p))/(1+loss[p]);
        }
        old.swap(u);u.swap(next);
    }
}
int main(){std::filesystem::create_directories("output");solve(false);solve(true);}
