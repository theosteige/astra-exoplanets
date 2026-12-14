// Sparse direct folding. Row j of the unit-period strip p uses the clock
// p + j / (cycles - 1). Round each *cumulative* delay once, independent of
// intermediate visits. Work only on occupied parts of the observation grid.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
#include <limits>

struct Piece { int cycle, lo, hi; };
struct Winner {float a=0; int row=-1, phase=-1, k=0; float num=0, den=0;};
static inline void add(float* __restrict x, const float* __restrict src, int n) {
    for (int i=0;i<n;++i) x[i]+=src[i];
}
static inline void consider(const float * __restrict s,const float * __restrict w,
        const float * __restrict c,float * __restrict score,int p,int j,int kmin,Winner *out) {
    float a=out[0].a,b=out[1].a;
    for(int i=0;i<p;++i) {
        const float t=s[i]*std::abs(s[i])/std::max(w[i],1.e-20f);
        score[i]=(c[i]>=kmin)? t : 0.f;
    }
    // Vector reductions finish before scalar position finding.
    for(int i=0;i<p;++i){
        a=std::max(a,score[i]);
        b=std::max(b,-score[i]);
    }
    if(a>out[0].a || b>out[1].a) {
        for(int i=0;i<p;++i) {
            if(score[i]>out[0].a && score[i]==a)
                out[0]={a,j,i,int(c[i]),s[i],w[i]};
            if(-score[i]>out[1].a && -score[i]==b)
                out[1]={b,j,i,int(c[i]),s[i],w[i]};
        }
    }
}

extern "C" int64_t period_grid(const float *num, const float *den,const float *count,
        int n,int pmin,int pmax,int kmin,double* dst) {
    if(pmin<3||pmax<pmin||pmax>50000||n<=0||n>5000000||kmin<2)return -1;
    std::vector<int> next(n+1),prev(n+1);
    next[n]=n; prev[0]=-1;
    for(int i=n-1;i>=0;--i)next[i]=count[i]>0?i:next[i+1];
    for(int i=0;i<n;++i)prev[i+1]=count[i]>0?i:prev[i];
    std::vector<float> work(4*pmax);
    std::vector<Piece> rows;
    int64_t trials=0;
    for(int p=pmin;p<=pmax;++p) {
        // Last starting phase p is represented by phase zero of the next cycle
        // to within one sample. Include the extra endpoint for slopes > 0.
        const int cycles=(n-1)/p+1;
        if(cycles<kmin)continue;
        const int q=cycles-1;
        int m=p+1;
        if(m>pmax) work.resize(4*m);
        auto *s=work.data(),*w=s+m,*c=w+m,*sc=c+m;
        rows.clear();
        for(int k=0;k<cycles;++k) {
            int lo=next[k*p],hi=prev[std::min(n,k*p+k+m)]+1;
            if(lo<hi)rows.push_back({k,lo,hi});
        }
        if(int(rows.size())<kmin) continue;
        Winner out[2];
        for(int j=0;j<q;++j) {
            std::fill(s,c+m,0.f);
            const int size=p+(j>0);
            trials+=size;
            for(const Piece &r: rows) {
                const int start=r.cycle*p+int((int64_t(j)*r.cycle+q/2)/q);
                const int lo=std::max(start,r.lo);
                const int l=std::min(start+size,r.hi)-lo;
                if(l<=0)continue;
                const int offset=lo-start;
                add(s+offset,num+lo,l);
                add(w+offset,den+lo,l);
                add(c+offset,count+lo,l);
            }
            consider(s,w,c,sc,size,j,kmin,out);
        }
        for(int h=0;h<2;++h){
            const Winner &r=out[h];
            if(r.row<0)continue;
            auto v=dst+((p-pmin)*2+h)*6;
            v[0]=double(p)+double(r.row)/q;
            v[1]=r.phase;v[2]=r.k;v[3]=std::sqrt(r.a);
            v[4]=r.num;v[5]=r.den;
        }
    }
    return trials;
}

