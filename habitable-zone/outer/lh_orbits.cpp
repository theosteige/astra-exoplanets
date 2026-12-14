// Exploratory, coplanar, prograde Newtonian transit times with astrocentric
// acceleration and Jacobi initial conditions. Length unit makes G Mstar = 1.
#include <cmath>
#include <algorithm>
struct Vec {double x,y;};
static inline Vec operator+(Vec a,Vec b){return {a.x+b.x,a.y+b.y};}
static inline Vec operator-(Vec a,Vec b){return {a.x-b.x,a.y-b.y};}
static inline Vec operator*(double m,Vec a){return {m*a.x,m*a.y};}
static inline double inv3(Vec a){double r=a.x*a.x+a.y*a.y;return 1./(r*std::sqrt(r));}
constexpr double tau=6.283185307179586476925286766559;
constexpr double w1=.78451361047755726381949763,w2=.23557321335935813368479318;
constexpr double w3=-1.17767998417887100694641568,w4=1.-2.*(w1+w2+w3);
constexpr double k[]={w1,w2,w3,w4,w3,w2,w1};
static inline double crossing(double yl,double yr,double vl,double vr){
  double f=yl/(yl-yr);
  double a=2.*(yl-yr)+vl+vr,b=3.*(yr-yl)-2.*vl-vr;
  for(int i=0;i<4;i++)f-=(((a*f+b)*f+vl)*f+yl)/((3.*a*f+2.*b)*f+vl);
  return f;
}
template <int N>
static int run(double step,double span,const double* params,int length,double* times){
  Vec pos[N],vel[N],cm{},cv{};double mass[N],mt=1.;int count[N]={};
  for(int i=0;i<N;i++){
    const double* p=params+5*i; // period, epoch, mass ratio, eccentricity, argument in radians
    mass[i]=p[2];double e=p[3],om=p[4]-.25*tau;
    if(!(p[0]>1&&e<.5&&e>=0&&mass[i]>=0)) return 1;
    double q=std::sqrt(1.-e*e),E0=std::atan2(-q*std::sin(om),e+std::cos(om));
    double M=std::remainder(E0-e*std::sin(E0)-tau*p[1]/p[0],tau),E=M;
    for(int j=0;j<12;j++)E-=(E-e*std::sin(E)-M)/(1.-e*std::cos(E));
    double mu=mt+mass[i],a=std::cbrt(p[0]*p[0]*mu/(tau*tau));
    Vec ex{std::cos(om),std::sin(om)},ey{-std::sin(om),std::cos(om)};
    double c=std::cos(E),s=std::sin(E);
    pos[i]=cm+a*((c-e)*ex+(q*s)*ey);
    vel[i]=cv+(std::sqrt(mu/a)/(1.-e*c))*((-s)*ex+(q*c)*ey);
    cm=(1./mu)*(mt*cm+mass[i]*pos[i]);cv=(1./mu)*(mt*cv+mass[i]*vel[i]);mt=mu;
  }
  int n=std::ceil(span/step);
  for(int it=0;it<n;it++){
    double py[N],vy[N];
    for(int i=0;i<N;i++){
      py[i]=pos[i].y;vy[i]=vel[i].y;
      pos[i]=pos[i]+(.5*step*k[0])*vel[i];
    }
    for(int j=0;j<7;j++){
      Vec acc[N],ind{};
      for(int i=0;i<N;i++){
        acc[i]=(-inv3(pos[i]))*pos[i];ind=ind+mass[i]*acc[i];
      }
      for(int i=0;i<N;i++)for(int l=0;l<i;l++){
        Vec d=pos[i]-pos[l],g=inv3(d)*d;
        acc[l]=acc[l]+mass[i]*g;acc[i]=acc[i]-mass[l]*g;
      }
      for(int i=0;i<N;i++){
        vel[i]=vel[i]+(step*k[j])*(acc[i]+ind);
        pos[i]=pos[i]+(.5*step*(k[j]+(j==6?0.:k[j+1])))*vel[i];
      }
    }
    for(int i=0;i<N;i++){
      if(py[i]<0&&pos[i].y>=0.&&pos[i].x>0.){
        double f=crossing(py[i],pos[i].y,step*vy[i],step*vel[i].y);
        if(!(f>=0.&&f<=1.)||count[i]>=length)return 2;
        times[length*i+count[i]++]=(it+f)*step;
      }
    }
  }
  return 0;
}
extern "C" int transit(int n,double step,double span,const double* params,int length,double* times){
  if(n==4)return run<4>(step,span,params,length,times);
  if(n==5)return run<5>(step,span,params,length,times);
  return 3;
}
