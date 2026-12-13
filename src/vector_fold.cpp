// Compute box maxima on multiple time series sharing a cadence and variance.
// Chunk winners match bls.cpp, on the sub-grid P >= 3 d. Accumulation in
// single precision as in the original search. Both signs are returned.
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstring>
using Four = float __attribute__((ext_vector_type(4)));
using IntFour = int __attribute__((ext_vector_type(4)));
#ifndef LANES
#define LANES 16
#endif
constexpr int N=LANES, Parts=N/4;
struct Vec { Four x[Parts]; };
extern "C" int fold_many(const double* __restrict t,const float* __restrict w,
    const Vec* __restrict wy,int n,const double* __restrict f,const int* __restrict m0,
    const int* __restrict ds,int nt,int nd,double sw0,const float* __restrict means,
    int chunk,float* __restrict idx){
    if (*std::min_element(m0,m0+nt)<6) return 1;
    int maxm=*std::max_element(m0,m0+nt);
    std::vector<Vec> map(maxm+64);
    std::vector<float> wt(maxm+64);
    std::vector<int> ix(n);
    Vec mu;std::memcpy(&mu,means,sizeof(mu));
    const float sw=sw0;
    Vec vp={},vm={};
    int b0=0;
    for(int k=0;k<nt;k++){
        if(k%chunk==0){vp=Vec{};vm=Vec{};b0=(k/chunk)*2*N*6;}
        int m=m0[k];
        float *q=wt.data();Vec* v=map.data();
        std::fill(q,q+m+1,0.f);std::fill(v,v+m+1,Vec{});
        for(int j=0;j<n;j++){
            double r=t[j]*f[k];ix[j]=int((r-int(r))*m);
        }
        for(int j=0;j<n;j++){
            int h=ix[j];q[h]+=w[j];
            #pragma clang loop unroll(full)
            for(int l=0;l<Parts;l++)v[h].x[l]+=wy[j].x[l];
        }
        auto dmax=ds[k*nd+nd-1];
        if (dmax>63 || dmax>=m) return 2;
        for(int h=0;h<dmax;h++){v[m+h]=v[h];q[m+h]=q[h];}
        for(int a=0;a<nd;a++){
            int d=ds[k*nd+a];if(a&&d==ds[k*nd+a-1])continue;
            Vec y={};float u=0;
            for(int i=0;i<d;i++){u+=q[i];for(int l=0;l<Parts;l++)y.x[l]+=v[i].x[l];}
            float minw=.21f*(sw*(float(d)/m));
            for(int j=0;j<m;j++){
                float e=u*(1.f-u/sw);
                if(u>minw&&e>0){
                    IntFour hit={};
                    Vec ex;
                    #pragma clang loop unroll(full)
                    for(int l=0;l<Parts;l++){
                        Four r=y.x[l]-u*mu.x[l];ex.x[l]=r;
                        hit|=(r*r>(r>0.f?vp.x[l]:vm.x[l])*e);
                    }
                    if(__builtin_expect(bool(hit[0]|hit[1]|hit[2]|hit[3]),0)){
                        for(int z=0;z<N;z++){
                            float v0=ex.x[z/4][z%4];bool inv=v0<=0;
                            Vec& top=inv?vm:vp;
                            if(v0*v0>e*top.x[z/4][z%4]){
                                float val=v0*v0/e;
                                float* r=idx+b0+(inv*N+z)*6;
                                r[0]=val;r[1]=k;r[2]=j;r[3]=d;r[4]=u;r[5]=v0/e;
                                top.x[z/4][z%4]=val;
                            }
                        }
                    }
                }
                u+=q[j+d]-q[j];
                for(int l=0;l<Parts;l++)y.x[l]+=v[j+d].x[l]-v[j].x[l];
            }
        }
    }
    return 0;
}

