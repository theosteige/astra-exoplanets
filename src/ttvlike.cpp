// Integrate shared light-curve shapes and a two-dimensional linear ephemeris.
// Each row K contains conditional shifts in minutes. No posterior-width
// approximation is used. T stores the per-event likelihood on a time grid.
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>
extern "C" int ttvlike(int n, int ne, int nt, int ns, int ng,
 const double *K, const double *D, const double *T, const double *prior,
 const double *logwt, double *out, int keep) {
 if(n<=0||ne<=1||ns<1||ns>128||nt<3||nt%2!=1||ng<1) return -1;
 std::vector<double> scratch(ns),rows(ng);
 for(int j=0;j<n;++j){
   const double* r=K+j*ne;
   for(int g=0;g<ng;++g){
     const double* d=D+g*ne;
     std::copy(prior,prior+ns,scratch.begin());
     bool bad=false;
     for(int e=0;e<ne;++e){
       double pos=r[e]+d[e]+nt/2;
       if(!(pos>=0.0&&pos<=nt-1)){bad=true;break;}
       int idx=std::min(nt-2,(int)pos);
       double f=pos-idx;
       const double* a=T+(e*nt+idx)*ns;
       for(int k=0;k<ns;++k) scratch[k]+=a[k]+f*(a[ns+k]-a[k]);
     }
     if(bad){rows[g]=-std::numeric_limits<double>::infinity();continue;}
     double t=0.;
     // Each stored log likelihood has its maximum removed by the caller.
     // Prior is normalized. Total exponent is non-positive for all terms.
     for(int k=0;k<ns;k++) t+=std::exp(scratch[k]);
     rows[g]=t>0.?std::log(t)+logwt[g]:-std::numeric_limits<double>::infinity();
   }
   if(keep) std::copy(rows.begin(),rows.end(),out+(long long)j*ng);
   else {
     double top=*std::max_element(rows.begin(),rows.end());
     if(!std::isfinite(top)){out[j]=top;continue;}
     double s=0.;
     for(double v:rows)s+=std::exp(v-top);
     out[j]=top+std::log(s);
   }
 }
 return 0;
}

