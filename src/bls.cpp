// Compact duration-dependent weighted box scan. Implements phase folding,
// BLS difference of in/out means, both dimming and brightening at every trial.
// t in days from first sample, wy in negative fractional flux times weights.
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
struct Bin { float w, s; };
extern "C" int fold(const double* __restrict tp, const float* __restrict w,
                   const float* __restrict wy, int n, const double* __restrict freq,
                   const int* __restrict nbin, const int* __restrict ds, int nt, int nd,
                   double sumw, double sumwy, int chunk, double* __restrict out){
    int capacity=*std::max_element(nbin,nbin+nt);
    if(capacity>100000 || *std::min_element(nbin,nbin+nt)<5) return -1;
    std::vector<Bin> storage(capacity*2+5);
    auto bins=storage.data();
    std::vector<int> pix(n+16);
    auto ix=pix.data();
    float sw=float(sumw), avg=float(sumwy/sumw);
    for(int k=0;k<nt;k++) {
        double f=freq[k];
        int m=nbin[k];
        std::fill(bins,bins+m+1,Bin{0,0});
        // Separate folding and scatter for compiler vectorization.
        for(int i=0;i<n;i++){
            double x=tp[i]*f;
            ix[i]=int((x-int(x))*m);
        }
        for(int i=0;i<n;i++){
            auto& h=bins[ix[i]];
            h.w+=w[i]; h.s+=wy[i];
        }
        int dmax=ds[k*nd+nd-1];
        if(dmax>=m || dmax<1) return -2;
        // Repeat head. Copying here saves a branch at each trial phase.
        for(int j=0;j<dmax;j++)bins[m+j]=bins[j];
        // Folded weights and powers are accumulated over windows.
        double* r=out+12*(k/chunk);
        for(int di=0;di<nd;di++){
            int d=ds[k*nd+di];
            if(di && d==ds[k*nd+di-1]) continue;
            float u=0.,v=0.;
            for(int j=0;j<d;j++){u+=bins[j].w;v+=bins[j].s;}
            const float expected=sw*(float(d)/m);
            const float wm=.21f*expected;
            float bestplus=r[0],bestminus=r[6];
            for(int j=0;j<m;j++){
                float excess=v-u*avg;
                float eff=u*(1.f-u/sw);
                float val=excess*excess;
                double* b=excess>0?r:r+6;
                if(u>wm && eff>0 && val>eff*(excess>0?bestplus:bestminus)){
                    float z=val/eff;
                    b[0]=z;b[1]=k;b[2]=j;b[3]=d;b[4]=u;b[5]=excess/eff;
                    if(excess>0)bestplus=z;else bestminus=z;
                }
                u+=bins[j+d].w-bins[j].w;
                v+=bins[j+d].s-bins[j].s;
            }
        }
    }
    return 0;
}
