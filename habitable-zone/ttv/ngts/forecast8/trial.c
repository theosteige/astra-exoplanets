/* Local matched filter with linear nuisance projection. No phase refinement. */
#include <math.h>
#include <stddef.h>
static inline int lower(const double*t,int n,double x){
 int a=0,b=n;
 while(a<b){int m=(a+b)>>1;if(t[m]<x)a=m+1;else b=m;}
 return a;
}
static inline double tpl(double x,double w,double t){
 double a=0.;
 for(int j=-2;j<=2;j++)a+=fmin(1.,fmax(0.,(.5-fabs(x+j*w*.2)/t)/.15));
 return .2*a;
}
void calendar(const double*t,const double*y,int n,double dt,double sigma,
 const double*models,int nd,int ns,double sg,double*out){
 for(int m=0;m<nd;m++){
  double p=models[3*m],e=models[3*m+1],h=models[3*m+2]/24.;
  double tw=2.35*h;
  for(int l=0;l<ns;l++){
   double*dst=out+6*(m*ns+l);
   double entry=e+l*p/ns;
   int start=(int)ceil((t[0]-entry-tw)/p),end=(int)floor((t[n-1]-entry+tw)/p);
   double s=0.,v=0.,large=-1.e100,li=0.,ld=0.;int nev=0;
   for(int k=start;k<=end;k++){
    double mid=entry+k*p;
    int a=lower(t,n,mid-tw),b=lower(t,n,mid+tw);
    if(b-a<6)continue;
    double x=0.,xx=0.,z=0.,zx=0.,g=0.,gx=0.,gg=0.,gz=0.;
    int left=0,right=0;
    for(int j=a;j<b;j++){
     double r=t[j]-mid,q=tpl(r,dt,h),u=sg*y[j];
     left+=(r<-.55*h);right+=(r>.55*h);
     x+=r;xx+=r*r;z+=u;zx+=r*u;g+=q;gx+=q*r;gg+=q*q;gz+=q*u;
    }
    if(left<2||right<2||g<fmax(.85,.5*h/dt))continue;
    double det=(b-a)*xx-x*x;if(det<=0.)continue;
    double a0=(g*xx-gx*x)/det,a1=(gx*(b-a)-g*x)/det;
    double slope=(gz-a0*z-a1*zx)/(sigma*sigma),info=(gg-a0*g-a1*gx)/(sigma*sigma);
    if(info<=0.)continue;
    s+=slope;v+=info;nev++;
    if(slope>large){large=slope;li=info;ld=mid;}
   }
   dst[0]=s;dst[1]=v;dst[2]=nev;dst[3]=nev>0?large:0.;dst[4]=li;dst[5]=ld;
  }
 }
}
