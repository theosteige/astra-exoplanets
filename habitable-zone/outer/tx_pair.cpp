// Exploratory planar, Newtonian star plus two planets. Coordinates relative
// to the star. The parameters specify osculating Jacobi elements at transit 0.
#include <cmath>
#include <algorithm>
struct Vec { double x,y; };
static inline Vec operator+(Vec a,Vec b){return {a.x+b.x,a.y+b.y};}
static inline Vec operator-(Vec a,Vec b){return {a.x-b.x,a.y-b.y};}
static inline Vec operator*(double c,Vec a){return {c*a.x,c*a.y};}
static inline double norm2(Vec a){return a.x*a.x+a.y*a.y;}
static inline double inv3(Vec a){double z=norm2(a);return 1./(z*std::sqrt(z));}
struct Orbit { Vec a,b,v,u; };
static inline void drift(Orbit& z,double h){
  z.a=z.a+h*z.v;z.b=z.b+h*z.u;
}
static inline void kick(Orbit& z,double h,double m,double q){
  Vec d=z.b-z.a;
  Vec x=inv3(z.a)*z.a,y=inv3(z.b)*z.b,w=inv3(d)*d;
  z.v=z.v+h*(q*(w-y)-(1.+m)*x);
  z.u=z.u-h*(m*(w+x)+(1.+q)*y);
}
static inline double zero(double yl,double yr,double zl,double zr){
  double f=yl/(yl-yr);
  double a=2.*(yl-yr)+zl+zr,b=3.*(yr-yl)-2.*zl-zr;
  for (int i=0;i<4;i++) f-=(((a*f+b)*f+zl)*f+yl)/((3.*a*f+2.*b)*f+zl);
  return f;
}
constexpr double tau=6.283185307179586476925286766559;
constexpr double w1=.78451361047755726381949763;
constexpr double w2=.23557321335935813368479318;
constexpr double w3=-1.17767998417887100694641568;
constexpr double w4=1.-2.*(w1+w2+w3);
constexpr double ks[]={w1,w2,w3,w4,w3,w2,w1};
extern "C" int pairs(double m,double q,double ratio,double e1x,double e1y,double e2x,double e2y,
    double lambda,int counts,int steps,double* out,double* outer,double*diag){
  if(m<0||q<0||ratio<=1.05||counts<1||steps<20)return 1;
  double h1=std::sqrt(1.-e1x*e1x-e1y*e1y);
  double e2=std::hypot(e2x,e2y),omega=std::atan2(e2y,e2x);
  if(!(h1>.5&&e2<.75))return 2;
  double rg=std::sqrt(1.+m),per=tau/rg;
  Vec a{h1*h1/(1.+e1x),0.},v=rg/h1*Vec{-e1y,1.+e1x};
  double mu=1.+m+q,r=std::cbrt(ratio*ratio*mu/(1.+m));
  double M=std::remainder(lambda-omega,tau),E=M;
  for(int i=0;i<12;i++)E-=(E-e2*std::sin(E)-M)/(1.-e2*std::cos(E));
  Vec p{std::cos(omega),std::sin(omega)},t{-std::sin(omega),std::cos(omega)};
  double c=std::cos(E),s=std::sin(E),f=std::sqrt(1.-e2*e2);
  Vec b=r*((c-e2)*p+f*s*t)+(m/(1.+m))*a;
  Vec u=(std::sqrt(mu/r)/(1.-e2*c))*((-s)*p+f*c*t)+(m/(1.+m))*v;
  double mind=1.e90;out[counts]=0.;
  for(int direction: {-1,1}){
    Orbit z{a,b,v,u};int n=0,n2=0;double dt=direction*per/steps;
    for(int i=0;i<(counts+4)*steps;i++){
      const double y0=z.a.y,vy0=z.v.y,y2=z.b.y,vy2=z.u.y;
      drift(z,.5*dt*ks[0]);
      for(int k=0;k<7;k++){
        kick(z,dt*ks[k],m,q);
        drift(z,.5*dt*(ks[k]+(k==6?0.:ks[k+1])));
      }
      mind=std::min(mind,norm2(z.b-z.a));
      if(!(mind>.0004&&norm2(z.a)>.04&&norm2(z.a)<12.))return 3;
      if(direction*y2<0.&&direction*z.b.y>=0.&&z.b.x>0.){
        double f0=zero(y2,z.b.y,dt*vy2,dt*z.u.y);
        if(!(f0>=0.&&f0<=1.))return 7;
        int k=direction>0?n2:-1-n2;
        if(std::abs(k)<=counts)outer[counts+k]=direction*(i+f0)/steps;
        ++n2;
      }
      if(direction*y0<0.&&direction*z.a.y>=0.&&z.a.x>0.){
        n++;
        double f0=zero(y0,z.a.y,dt*vy0,dt*z.v.y);
        if(!(f0>=0.&&f0<=1.))return 4;
        out[counts+direction*n]=direction*((i+f0)/steps-n);
        if(n==counts)break;
      }
    }
    if(n<counts)return 5;
  }
  diag[0]=std::sqrt(mind);diag[1]=r;
  return 0;
}
