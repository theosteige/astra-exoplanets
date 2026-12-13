// Guided frequency search conditional on one high-resolution K2 event.
// Score only non-anchor events. A second reduction is checked separately.
#include "transit_kernel.cpp"
struct PathResult {
    double period, evidence, dfit, zt, nt, nk, maxz, minz, first, last;
};
extern "C" int guided(const Cell* a, int size, int base, int step,
                      double epoch, double lo, double hi, double frac,
                      double sg, double depth, double sd, PathResult* out, int cap) {
    const double u=epoch*step-base;
    int nout=0;
    for (double p=lo; p<=hi; p*=1.+frac) {
        const double bins=p*step;
        double A=0.,B=0.,X=0.,Y=0.,mx=-1.e6,mn=1.e6,first=0.,last=0.;
        int nt=0,nk=0;
        for (auto block:active) {
            const int l=int(std::ceil((block.from-.5-u)/bins));
            for(int j=l;;j++){
                const double loc=u+j*bins;
                if(loc>=block.to+.5)break;
                if(j==0) continue;
                int ix=int(loc+.5);
                if(ix<0||ix>=size)continue;
                auto c=a[ix];
                if(!(c.iw>0.) || c.cover<.40) continue;
                double z=sg*c.z, iw=c.iw;
                if(c.sec>=200){X+=z*iw;Y+=iw*iw;nk++;continue;}
                if(nt==0)first=(ix+base)/double(step);
                last=(ix+base)/double(step);
                A+=z*iw;B+=iw*iw;nt++;
                mx=std::max(mx,z);mn=std::min(mn,z);
            }
        }
        if(nt<1 || mx<1.65 || A<=0. || B<=0.)continue;
        double w=1./(sd*sd);
        double d=std::clamp((A+X+w*depth)/(B+Y+w),.53*depth,1.48*depth);
        double lt=d*(A-.5*d*B),lk=d*(X-.5*d*Y);
        if(lt<2.5 || lk< -5.0 || mn< -2.5)continue;
        double s=lt+std::min(3.,lk)-.5*w*(depth-d)*(depth-d);
        if(s<2.0)continue;
        if(nout>=cap)return -1;
        out[nout++]={p,s,d,A/std::sqrt(B),double(nt),double(nk),mx,mn,first,last};
    }
    return nout;
}
