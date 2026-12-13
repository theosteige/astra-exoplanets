// Discovery only. Times are days from BJD_TDB 2457000. Depth units are ppm.
// The photometric red noise and the period search trials invalidate a Gaussian tail interpretation.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <numeric>
#include <cstdint>
struct P {
 double n, x,xx, y,xy, yy;
 P operator-(const P& b)const{return {n-b.n,x-b.x,xx-b.xx,y-b.y,xy-b.xy,yy-b.yy};}
};
struct Cell {float z, iw, cover, sec;};
double med(std::vector<double>& a) {
 if(a.empty())return 0.;
 auto h=a.begin()+a.size()/2; std::nth_element(a.begin(),h,a.end());
 return *h;
}
extern "C" double maps(const double* t,const double* y,int n,double dur,double cad,int sec,
         int first,int last,int start,int bins,Cell* out,double wn,double extent){
 if(n<22)return 0.;
 std::vector<P> c(n+1); c[0]={0.,0.,0.,0.,0.,0.};
 double tmid=.5*(t[n-1]+t[0]);
 for(int i=0;i<n;++i){
  auto u=c[i];double x=t[i]-tmid,Y=y[i];
  c[i+1]={u.n+1,u.x+x,u.xx+x*x,u.y+Y,u.xy+x*Y,u.yy+Y*Y};
 }
 const double hw=.435*dur, ramp=std::hypot(.135*dur,cad);
 const double outer=hw+.5*ramp,inner=std::max(0.,hw-.5*ramp),L=extent*dur;
 const double steps[6]={-L,-outer,-inner,inner,outer,L};
 int k[6]={0};
 double expected=dur/cad;
 std::vector<double> zre, norm, scatter;
 std::vector<int> pos;
 for(int ii=first;ii<=last;ii++){
  double e=double(ii)/bins,b=e-tmid;
  for(int j=0;j<6;j++)while(k[j]<n&&t[k[j]]<e+steps[j])++k[j];
  const int pre=k[1]-k[0],post=k[5]-k[4],inside=k[4]-k[1];
  if(inside<2||inside<.33*expected || pre+post<.68*expected || std::min(pre,post)<.10*expected)continue;
  P a=c[k[5]]-c[k[0]],u=c[k[3]]-c[k[2]];
  if(a.n<6)continue;
  double q=u.n,qq=u.n,qx=u.x-b*u.n,qy=u.y;
  for(int j=0;j<2;j++){
   int l=1+2*j;
   P r=c[k[l+1]]-c[k[l]];
   double rx=r.x-b*r.n,rxx=r.xx-b*(r.x+rx);
   double pivot=outer/ramp,alpha=(j?-1.:1.)/ramp;
   double qs=pivot*r.n+alpha*rx, qxs=pivot*rx+alpha*rxx;
   q+=qs;qx+=qxs;qq+=pivot*qs+alpha*qxs;qy+=pivot*r.y+alpha*(r.xy-b*r.y);
  }
  double cvr=q/(.87*expected);
  if(cvr<.38 || cvr>1.4)continue;
  double x=a.x/a.n,xx=a.xx-a.x*x,xy=a.xy-x*a.y,cs=qx+(b-x)*q;
  if(xx<=0.)continue;
  double info=qq-q*q/a.n-cs*cs/xx;
  if(!(info>.09*expected))continue;
  double d=-qy+q*a.y/a.n+cs*xy/xx, z=d/std::sqrt(info);
  double s=std::sqrt(std::max(0.,(a.yy-a.y*a.y/a.n-xy*xy/xx-z*z)/(a.n-3.)));
  if(!std::isfinite(s+z))continue;
  zre.push_back(z);norm.push_back(std::sqrt(info));scatter.push_back(s);
  pos.push_back(ii-start);
  out[ii-start].cover=cvr;out[ii-start].sec=sec;
 }
 if(zre.size()<10)return 0.;
 auto mc=zre;double mu=med(mc);
 for(double& f:mc)f=std::abs(f-mu);
 double wd=std::max(wn,1.4826*med(mc));
 if(!(wd>0.))return 0.;
 for(size_t j=0;j<pos.size();j++){
  const double s=std::max(wd,.82*scatter[j]);
  out[pos[j]].z=(zre[j]-mu)/s;out[pos[j]].iw=norm[j]/s;
 }
 return wd;
}
struct Interval{int from,to;};
static thread_local std::vector<Interval> active;
extern "C" int intervals(int m,const int* endpoints){
 active.clear();
 for(int i=0;i<m;i++){
   int s=endpoints[2*i],e=endpoints[2*i+1];
   if(s>e)return 1;
   if(active.empty()||s>active.back().to+1)active.push_back({s,e});
   else active.back().to=std::max(e,active.back().to);
 }
 return 0;
}
struct Answer {double P,t0,z,drop,chi,rate,n,nsec,n2,n3,minz,maxz,depth,qsum,nfull,nsec2,edge,first,last;};
static inline Answer one(const Cell* a,int n,int offset,int step,double u,double p,double sign){
 double num=0.,wt=0.,zz=0.,maxz=-1e20,minz=1e20,top=0.,topw=0.,q=0.,edge=0.;
 int N=0,N2=0,N3=0,F=0,ns=0,ns2=0,prev=-1,prev2=-1,first=-1,last=-1;
 const double inv=1./p;
 for(auto block:active){
  int start=int(std::ceil((block.from-.5-u)*inv));
  for(int j=start;;j++){
  if(u+j*p>=block.to+.5)break;
  int i=int(u+j*p+.5);if(i<0||i>=n)continue;
  const Cell& h=a[i];if(h.iw<=0.)continue;
  double z=h.z*sign, w=h.iw;
  if(z>maxz){maxz=z;top=z*w;topw=w*w;edge=h.cover;}
  minz=std::min(minz,z);
  if(h.sec!=prev){prev=h.sec;ns++;}
  if(z>=2.0){N2++;if(h.sec!=prev2){prev2=h.sec;ns2++;}}
  if(z>=3.)N3++;
  if(h.cover>.80)F++;
  if(first<0)first=i;
  last=i;
  num+=z*w;wt+=w*w;zz+=z*z;N++;q+=h.cover;
 }
 }
 if(N<2||num<=0.||wt<=0.||maxz<2.)return {};
 double z=num/std::sqrt(wt);
 double drop=(num-top)/std::sqrt(std::max(1.e-25,wt-topw));
 double chi=std::max(0.,zz-z*z)/(N-1);
 double rate=.53*z+.47*drop-.76*std::max(0.,std::sqrt(chi)-1.16)
   -.34*std::max(0.,-minz-1.7)-.62*(ns2<2)-.42*(F<2)-.35*(N<=2);
 return {p/step,(u+offset)/step,z,drop,chi,rate,double(N),double(ns),double(N2),double(N3),minz,maxz,
         num/wt,q,double(F),double(ns2),edge,double(first+offset)/step,double(last+offset)/step};
}
extern "C" int search(const Cell* a,int n,int offset,int step,const int* seeds,int m,
                      double pmin,double pmax,double sign,double maxdepth,Answer* out,int cap){
 int num=0;
 for(int k=0;k<m;k++)for(int l=k+1;l<m;l++){
  const int u=seeds[k],v=seeds[l];int lo=std::max(1,int(std::ceil((v-u)/(step*pmax))));
  int hi=int(std::floor((v-u)/(step*pmin)));
  Answer best={},best2={};
  for(int j=lo;j<=hi;j++){
   double p=double(v-u)/j;
   Answer h=one(a,n,offset,step,u,p,sign);
   if(h.z<4.1||h.drop<1.8||h.depth>maxdepth)continue;
   if(h.n>=3){if(h.rate>best.rate)best=h;}
   else if(h.rate>best2.rate)best2=h;
  }
  for(const Answer& h:{best,best2})if(h.rate>2.8){if(num>=cap)return -1;out[num++]=h;}
 }
 return num;
}
extern "C" int refine(const Cell* a,int n,int offset,int step,const Answer* points,int m,double sign,
                      int spread,double maxdepth,Answer* out){
 for(int i=0;i<m;i++){
  Answer best=points[i]; const auto& x=points[i];
  int cycles=std::max(1,int(std::round((x.last-x.first)/x.P)));
  for(int u=-spread;u<=spread;u++)for(int v=-spread;v<=spread;v++){
   double t0=x.first*step-offset+u,p=x.P*step+double(v-u)/cycles;
   Answer h=one(a,n,offset,step,t0,p,sign);
   if(h.rate>best.rate&&h.depth<maxdepth)best=h;
  }
  out[i]=best;
 }
 return 0;
}
