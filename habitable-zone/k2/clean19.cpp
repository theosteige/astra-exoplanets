// Exposure-integrated signed local fits with known per-cadence reliability.
// Fit the linear and regularized quadratic background jointly with each transit.
// This file is independent of the earlier, unweighted profile implementation.
#include <algorithm>
#include <cmath>
namespace {
inline double trapezoid_integral(double x){
    constexpr double r=.13;
    if(x<=-.5)return 0.;
    if(x<r-.5)return .5*(x+.5)*(x+.5)/r;
    if(x<.5-r)return x+.5-.5*r;
    if(x<.5)return 1.-r-.5*(.5-x)*(.5-x)/r;
    return 1.-r;
}
}
extern "C" int clean_profile(const double* t,const double* flux,const double* weight,
                     int n,double sigma,double ref,int size,double step,double duration,
                     double cadence,double* output){
    if(!(n>100&&duration>cadence&&sigma>0.&&step>0.))return -1;
    const double exposure=cadence/duration;
    const double limit=std::max(3.85,.24/duration);
    int first=0,last=0;
    for(int i=0;i<size;i++){
        const double mid=ref+i*step;
        while(first<n&&t[first]<mid-duration*limit)first++;
        while(last<n&&t[last]<mid+duration*limit)last++;
        if(last-first<12)continue;
        double x1=0.,x2=0.,x3=0.,x4=0.,f=0.,xf=0.,qf=0.,ff=0.;
        double h=0.,xh=0.,qh=0.,hh=0.,hf=0.,best=0.,tot=0.;
        double nl=0.,nr=0.,available=0.;
        int inside=0;
        for(int j=first;j<last;j++){
            const double v=(t[j]-mid)/duration;
            const double a=std::abs(v)>.5*(1.+exposure)?0.:
                     (trapezoid_integral(v+exposure*.5)-trapezoid_integral(v-exposure*.5))/exposure;
            const double x=v/limit,q=x*x,y=flux[j],w=weight[j];
            if(v<-.68)nl+=w;
            if(v>.68)nr+=w;
            if(a>.12&&w>.12)inside++;
            tot+=w;x1+=x*w;x2+=q*w;x3+=q*x*w;x4+=q*q*w;
            f+=w*y;xf+=w*x*y;qf+=w*q*y;ff+=w*y*y;
            h+=w*a;xh+=w*x*a;qh+=w*q*a;hh+=w*a*a;hf+=w*y*a;
            best=std::max(best,w*a*a);
            available+=a;
        }
        if(nl<3.3||nr<3.3||inside<2||h*exposure<.31||hh<=0.||best>.89*hh)continue;
        const double var=x2-x1*x1/tot;
        if(var<1.e-8)continue;
        const double bf=xf-x1*f/tot,bh=xh-x1*h/tot,bq=x3-x1*x2/tot;
        const double cf=qf-x2*f/tot-bq*bf/var,ch=qh-x2*h/tot-bq*bh/var;
        const double qc=x4-x2*x2/tot-bq*bq/var+.025*tot;
        const double info=hh-h*h/tot-bh*bh/var-ch*ch/qc;
        if(info<.17)continue;
        const double numer=-(hf-f*h/tot-bf*bh/var-cf*ch/qc);
        const double scatter=ff-f*f/tot-bf*bf/var-cf*cf/qc-numer*numer/info;
        double* p=output+6*i;
        p[0]=numer/info;p[1]=std::sqrt(info)/sigma;p[2]=std::min(1.,h*exposure/.87);
        p[3]=std::sqrt(std::max(0.,scatter/(tot-4.)))/sigma;
        p[4]=best/hh;p[5]=1.-h/available;
    }
    return 1;
}
