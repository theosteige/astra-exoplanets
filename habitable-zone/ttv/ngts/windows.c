/* Weighted linear baseline and a finite-duration trapezoid centered in each
   valid interval. The flux convention is positive for a loss of light. */
#include <stddef.h>
#include <math.h>
#include <stdint.h>
void windows(const double*t,const double*y,const double*w,int nx,int ng,double d,double span,
  double*z,double*weight){
 int a=0,b=0;
 double width=fmin(84.,span*d);
 for(int i=0;i<ng;i++){
  while(a<nx&&t[a]<i-width)a++;
  if(a==nx)break;
  if(t[a]>i+width){i=(int)fmax(i,ceil(t[a]-width)-1);continue;}
  while(b<nx&&t[b]<=i+width)b++;
  if(b-a<10)continue;
  double u0=0,u1=0,u2=0,v0=0,v1=0,s0=0,s1=0,hh=0,hy=0,yy=0;
  int n=0,l=0,r=0,q=0;
  for(int j=a;j<b;j++){
   double dx=t[j]-i,x=dx/d,ww=w[j],f=y[j];
   if(fabs(dx)>width||ww<=0.)continue;
   double h=fmin(1.,fmax(0.,(.5-fabs(x))/.15));
   l+=x<-.54;r+=x>.54;q+=fabs(x)<.5;n++;
   u0+=ww;u1+=ww*x;u2+=ww*x*x;v0+=ww*f;v1+=ww*f*x;
   s0+=ww*h;s1+=ww*h*x;hh+=ww*h*h;hy+=ww*h*f;yy+=ww*f*f;
  }
  if(l<3||r<3||l+r<.72*d||q<.54*d||n<12)continue;
  double det=u0*u2-u1*u1;
  if(det<=0.)continue;
  double p=(u2*s0-u1*s1)/det,g=(u0*s1-u1*s0)/det;
  double info=hh-p*s0-g*s1,signal=hy-p*v0-g*v1;
  if(info<=0.)continue;
  double rss=yy-((u2*v0-u1*v1)*v0+(u0*v1-u1*v0)*v1)/det-signal*signal/info;
  double beta=sqrt(fmax(1.,rss/(n-3.)));
  weight[i]=sqrt(info)/beta;z[i]=signal/sqrt(info)/beta;
 }
}
#define NC 11
static inline void measure(const double*z,const double*w,int n,double p,double e,int sg,double*best,double*two){
 double t=e-floor(e/p)*p;
 double s=0.,v=0.,largest=0.,lv=0.,raw=0.,b1=-1e30,b2=-1e30;
 int num=0,keep=0;
 for(;t<n-.5;t+=p){
  int j=(int)(t+.5);if(j<0||w[j]<=0.)continue;
  double a=sg*z[j],wt=w[j],u=fmin(10.,fmax(-10.,a))*wt;
  s+=u;v+=wt*wt;raw+=a*wt;
  if(u>largest){largest=u;lv=wt*wt;}
  if(a>b1){b2=b1;b1=a;}else if(a>b2)b2=a;
  num++;keep+=a>1.35;
 }
 if(num<2||keep<2||v<=lv||s<=largest)return;
 double agg=s/sqrt(v),loo=(s-largest)/sqrt(v-lv);
 if(num==2){if(!two||b2<3.35)return;best=two;}
 double rank=.65*agg+.35*loo;
 if(rank<=best[0])return;
 best[0]=rank;best[1]=p;best[2]=e;best[3]=agg;best[4]=loo;
 best[5]=num;best[6]=keep;best[7]=raw/sqrt(v);best[8]=raw/v;best[9]=1./sqrt(v);best[10]=b2;
}
void scan(const double*z,const double*w,int n,const int*peak,int first,int total,double low,double high,
  double gap,int sg,int nb,double*main,double*two){
 double range=1./low-1./high;
 for(int i=0;i<first;i++){
  for(int j=i+1;j<total;j++){
   double a=peak[i],b=peak[j],diff=fabs(a-b); if(diff<gap)continue;
   int bot=(int)ceil(diff/high),top=(int)floor(diff/low);
   for(int k=bot;k<=top;k++){
    double p=diff/k;int c=(int)((1./low-1./p)*nb/range);
    if(c<0)c=0;
    if(c>=nb)c=nb-1;
    int ix=NC*(i*nb+c);
    measure(z,w,n,p,a,sg,main+ix,two+ix);
   }
  }
 }
}
void refine(const double*z,const double*w,int n,int count,double low,double high,double wid,int sg,double*out,int pair){
 for(int i=0;i<count;i++){
  double*best=out+i*NC;
  for(int j=0;j<3;j++){
   double p=best[1],e=best[2];e+=round((n*.5-e)/p)*p;
   double scale=wid*(j==0?.15:j==1?.045:.016);
   for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++){
    double trial=p+a*scale*2.*p/n;
    if(trial>=low&&trial<=high){
     double dummy[NC]={0};
     measure(z,w,n,trial,e+b*scale,sg,pair?dummy:best,pair?best:NULL);
    }
   }
  }
 }
}
