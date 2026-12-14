/* Exposure-integrated trapezoid with a local intercept and slope projected out. */
#include <math.h>
static int lower(const double*t,int n,double x) {
 int a=0,b=n;
 while(a<b){int m=(a+b)/2;if(t[m]<x)a=m+1;else b=m;}
 return a;
}
static double area(double x,double h,double g) {
 double y=fabs(x),u=(h-y);
 if(y<h-g)return x;
 if(u<0.)u=0.;
 return copysign(h-g*.5-.5*u*u/g,x);
}
void recur(const double*t,const double*y,int n,double dt,double sigma,
 const double*models,int nm,int ns,double sg,double*out){
 for(int m=0;m<nm;m++){
  const double*model=models+4*m;
  double p=model[0],e=model[1],h=model[2]/24.,ing=h*model[3],tw=3.45*h;
  for(int l=0;l<ns;l++){
   double*dst=out+6*(m*ns+l),anchor=e+l*p/ns;
   int start=(int)ceil((t[0]-anchor)/p),end=(int)floor((t[n-1]-anchor)/p);
   double s=0.,v=0.,large=-1.e100,li=0.,lc=0.;int nev=0;
   for(int k=start;k<=end;k++){
    double mid=anchor+k*p;
    int a=lower(t,n,mid-tw),b=lower(t,n,mid+tw);
    if(b-a<9)continue;
    double x=0.,xx=0.,z=0.,zx=0.,g=0.,gx=0.,gg=0.,gz=0.;int left=0,right=0;
    for(int j=a;j<b;j++){
     double r=t[j]-mid,u=sg*y[j],q=0.;
     if(fabs(r)<.5*(h+dt))q=(area(r+.5*dt,.5*h,ing)-area(r-.5*dt,.5*h,ing))/dt;
     left+=(r<-.6*h);right+=(r>.6*h);
     x+=r;xx+=r*r;z+=u;zx+=r*u;g+=q;gx+=q*r;gg+=q*q;gz+=q*u;
    }
    if(left<2||right<2||g<.47*h/dt)continue;
    double det=(b-a)*xx-x*x;if(det<=0.)continue;
    double a0=(g*xx-gx*x)/det,a1=(gx*(b-a)-g*x)/det;
    double slope=(gz-a0*z-a1*zx)/(sigma*sigma),info=(gg-a0*g-a1*gx)/(sigma*sigma);
    if(info<=0.)continue;
    s+=slope;v+=info;nev++;
    if(slope>large){large=slope;li=info;lc=mid;}
   }
   dst[0]=s;dst[1]=v;dst[2]=nev;dst[3]=nev>0?large:0.;dst[4]=li;dst[5]=lc;
  }
 }
}
