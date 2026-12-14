// Local matched filter. Prewhiten both the data and the exposure-integrated
// templates. A fresh constant and slope are projected out at every event time.
#include <cmath>
#include <algorithm>
using namespace std;
namespace {
static inline double integrated(double u) {
    const double a=.135;
    u=min(1.,max(0.,u+.5));
    if(u<a)return .5*u*u/a;
    if(u>1.-a)return 1.-a-.5*(1.-u)*(1.-u)/a;
    return u-.5*a;
}
static inline double signal(double t,double d,double dt) {
    if(abs(t)>.5*(d+dt))return 0.;
    return (integrated((t+.5*dt)/d)-integrated((t-.5*dt)/d))*d/dt;
}
}
extern "C" int deep_profile(const double* a,int n,double origin,double step,int grid,
                             double d,double cad,double sig,double rho,double* output) {
    if(n<50||grid<=0||step<=0.||cad<=0.||sig<=0.||d<cad||abs(rho)>.8)return -1;
    int begin=0,end=0;
    const double r=max(.151,3.05*d),factor=1./sqrt(1.-rho*rho);
    for(int j=0;j<grid;++j){
        double t=origin+j*step;
        while(begin<n&&a[3*begin]<t-r)begin++;
        while(end<n&&a[3*end]<=t+r)end++;
        if(end-begin<10)continue;
        double c0=0.,c1=0.,c2=0.,hz=0.,h0=0.,h1=0.,y0=0.,y1=0.,h2=0.,yy=0.;
        double ph=0.,px=0.,py=0.,pw=0.,coverage=0.,largest=0.,wing=0.,wing_n=0.;
        int left=0,right=0,inside=0;
        for(int i=begin;i<end;++i){
            double u=a[3*i]-t,x=u/r,y=a[3*i+1]/sig,w=a[3*i+2];
            double h=signal(u,d,cad);
            coverage+=h*w;largest=max(largest,h*w);
            if(h>.055&&w>.15)inside++;
            if(abs(u)>.8*d+.35*cad&&w>.25){
                left+=u<0.;right+=u>0.;
                wing+=min(9.,y*y)*w;wing_n+=w;
            }
            double k0=1.,k1=x,q=h,s=y,v=w;
            if(i>begin&&a[3*i]-a[3*i-3]<1.42*cad&&min(w,pw)>.22){
                k0=(1.-rho)*factor;k1=(x-rho*px)*factor;
                q=(h-rho*ph)*factor;s=(y-rho*py)*factor;
                v=min(w,1.5*pw);
            }
            ph=h;px=x;py=y;pw=w;
            c0+=v*k0*k0;c1+=v*k0*k1;c2+=v*k1*k1;
            hz+=v*q*s;h0+=v*q*k0;h1+=v*q*k1;y0+=v*k0*s;y1+=v*k1*s;
            h2+=v*q*q;yy+=v*s*s;
        }
        if(left<3||right<3||coverage*cad/d<.51||inside<2||largest>coverage*.84)continue;
        double det=c0*c2-c1*c1;
        if(det<1.e-5)continue;
        double g0=(h0*c2-h1*c1)/det,g1=(h1*c0-h0*c1)/det;
        double hh=h2-h0*g0-h1*g1,hy=hz-y0*g0-y1*g1;
        double ww=yy-(y0*y0*c2-2.*y0*y1*c1+y1*y1*c0)/det;
        if(hh<=.04)continue;
        double noise=sqrt(max(1.,(ww-hy*hy/hh)/max(2.,c0-3.)/1.70));
        noise*=sqrt(max(1.,wing/max(1.,wing_n)/2.4));
        const double w=sqrt(hh)/(noise*sig),depth=-hy/hh*sig;
        output[2*j]=depth*w;output[2*j+1]=w;
    }
    return 1;
}
