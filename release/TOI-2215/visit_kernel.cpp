// Independent time-domain transit and Matérn likelihood checks for HIP 8152.
// Delta times and shifts are days, anomalies radians. Positive orbital y points
// toward the observer. t0 is inferior conjunction (f+omega=pi/2).
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
static constexpr double PI=3.14159265358979323846;
extern "C" int trace(int n, const double* tm, const double* cy, const double* ex,
        double epoch_shift, double period_shift, double P, double a,
        double k,double b,double e,double om,int ns,int* ix,double* z){
    double cw=std::cos(om),sw=std::sin(om);
    double q=std::sqrt((1.-e)*(1.+e)), ci=b*(1.+e*sw)/(q*q*a);
    if(ci>1.||e>=1.||e<0.||a<=0.||ns<1)return -1;
    const double E0=std::atan2(q*cw,e+sw), M0=E0-e*std::sin(E0);
    const double n0=2*PI/P;
    const double vmax=a*n0*std::sqrt((1.+e)/(1.-e));
    int j=0;
    for(int i=0;i<n;i++){
        double t=tm[i]-(epoch_shift+period_shift*cy[i]);
        double dM=n0*t, M=M0+dM, E=E0+dM*(1.+e*sw)/(q*q);
        double s=0,c=1,r=0;
        if(e>.7){
            M=std::remainder(M,2*PI);
            E=M+std::copysign(.85*e,std::sin(M));
        }
        for(int h=0;h<22;h++){
            s=std::sin(E);c=std::cos(E);r=1.-e*c;
            double d=(E-e*s-M)/r;
            if(std::abs(d)<2.e-14)break;
            if(h>=21)return -2;
            E-=d;
        }
        const double x=a*((c-e)*cw-q*s*sw),y=a*((c-e)*sw+q*s*cw);
        double yp=y*ci;
        const double upper=1.+k+vmax*.5*ex[i];
        if(y<0.||x*x+yp*yp>upper*upper)continue;
        ix[j++]=i;
        const double vx=a*n0*(-s*cw-q*c*sw)/r,vy=a*n0*(-s*sw+q*c*cw)*ci/r;
        const double acc=-n0*n0/(r*r*r), dr3=3.*e*s*n0/(r*r);
        // Midpoints of short subexposures. Local Kepler series through jerk.
        for(int h=0;h<ns;h++){
            double dt=((h+.5)/ns-.5)*ex[i];
            double eta=acc*dt*dt;
            double X=1.+eta*(.5-dt*dr3/6.), V=dt*(1.+eta/6.);
            double u=X*x+V*vx,v=X*yp+V*vy;
            z[(j-1)*ns+h]=std::sqrt(u*u+v*v);
        }
    }
    return j;
}
// Whiten [data-model,1,t] by a stationary two-state innovations recursion.
// Stationary covariance A I.  At eps=0 this is an exact Matérn-3/2 process.
// At eps=.01 it equals celerite2's small-frequency approximation.
extern "C" double whiten(int nw,const int* end,const double* dt,
    const double* y,const double* x,const double* sig2,const double* mult2,
    double A,double rate,double eps){
    const double w=std::sqrt(rate*rate+eps*eps);
    double value=0.;
    int i=0;
    for(int win=0;win<nw;win++){
        double u=A,v=0.,p=A,rr=0.,xp=0.,qq=0.,xr=0.,qp=0.,rp=0.;
        double h0=0.,h1=0.,h2=0.,g0=0.,g1=0.,g2=0.;
        const double s2=mult2[win];
        for(;i<end[win];i++){
            const double d=dt[i];
            const double a0=std::exp(-rate*d);
            const double B=eps==0.?d:std::sin(eps*d)/eps;
            const double C=eps==0.?1.:std::cos(eps*d);
            const double a=a0*(C+rate*B),b=a0*w*B,c=-b,f=a0*(C-rate*B);
            const double Z00=a*(u-A)+b*v,Z01=a*v+b*(p-A);
            const double Z10=c*(u-A)+f*v,Z11=c*v+f*(p-A);
            u=A+Z00*a+Z01*b;v=Z00*c+Z01*f;p=A+Z10*c+Z11*f;
            const double D=u+s2*sig2[i];
            if(!(D>0.))return -std::numeric_limits<double>::infinity();
            value+=std::log(D);
            const double inv=1./D, k1=u*inv,k2=v*inv;
            u-=k1*u;p-=k2*v;v-=k1*v;
            const double hh0=a*h0+b*g0,hh1=a*h1+b*g1,hh2=a*h2+b*g2;
            const double r0=y[i]-hh0,r1=1.-hh1,r2=x[i]-hh2;
            g0=c*h0+f*g0+k2*r0;g1=c*h1+f*g1+k2*r1;g2=c*h2+f*g2+k2*r2;
            h0=hh0+k1*r0;h1=hh1+k1*r1;h2=hh2+k1*r2;
            rr+=r0*r0*inv;xp+=r1*r2*inv;qq+=r1*r1*inv;
            xr+=r2*r0*inv;qp+=r2*r2*inv;rp+=r0*r1*inv;
        }
        double det=qq*qp-xp*xp;
        if(!(det>0.))return -std::numeric_limits<double>::infinity();
        value+=rr-(qp*rp*rp+qq*xr*xr-2*xp*xr*rp)/det+std::log(det);
    }
    return -.5*value;
}
