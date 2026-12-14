// Project a trapezoid convolved with a top-hat integration window through
// a nuisance intercept and slope, independently in each transit segment.
#include <cmath>
#include <algorithm>
static inline double integ(double t,double h,double g){
 if(t<0)return -integ(-t,h,g);
 if(t>=h)return h-g*.5;
 if(t<=h-g)return t;
 double u=h-t;return h-g*.5-.5*u*u/g;
}
extern "C" void profile(const double* obs,int nw,const int* end,const double* coef,int nt,const double* trial,double* results,int detail){
 for(int j=0;j<nt;j++){
   const double* p=trial+j*4;
   double h=.5*p[2],g=p[2]*p[3],sum_y=0,sum_w=0;
   int start=0;
   for(int i=0;i<nw;i++){
     const double* z=coef+i*6;
     double center=p[0]+p[1]*z[0],e=z[1]*.5,w=z[2],mean=z[3],ixx=z[4],invn=z[5];
     double k=0,k2=0,ky=0,kx=0;
     for(int l=start;l<end[i];l++){
       double t=obs[2*l]-center;
       if(std::abs(t)>=h+e)continue;
       double r=(integ(t+e,h,g)-integ(t-e,h,g))/(2*e);
       k+=r;k2+=r*r;ky+=r*obs[2*l+1];kx+=r*(obs[2*l]-mean);
     }
     double wy=ky*w,ww=std::max(0.,k2-k*k*invn-kx*kx*ixx)*w;
     if(ww<=0){wy=0;ww=0;}
     if(detail){
       double* r=results+2*(j*nw+i);r[0]=wy;r[1]=ww;
     }
     sum_y+=wy;sum_w+=ww;
     start=end[i];
   }
   if(!detail){results[j*2]=sum_y;results[j*2+1]=sum_w;}
 }
}
