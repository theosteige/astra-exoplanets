// Weighted quadratic detrending and finite-cadence transit likelihood for K2.
// Scan sparse pairs separated by an integer number of periods, retaining both signs.
// Scores rank trial ephemerides, without any probabilistic interpretation.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
using std::min;using std::max;
inline double pos(double x){return max(0.,x);}
inline double rect(double v,double h){return min(2*h,pos(v+h));}
// Unit depth trapezoid of duration one, ramp .13, integrated over one exposure.
inline double area(double x){
  const double r=.13;
  if (x<-.5)return 0.;
  if (x<r-.5)return .5*(x+.5)*(x+.5)/r;
  if (x<.5-r)return x+.5-.5*r;
  if (x<.5)return 1.-r-.5*(x-.5)*(x-.5)/r;
  return 1.-r;
}
inline double transit(double v,double e){
 if(std::abs(v)>.5+.5*e)return 0.;
 return (area(v+.5*e)-area(v-.5*e))/e;
}
extern "C" int filter_k2(const double*t,const double*y,int n,double sig,double ref,
                         int size,double step,double dur,double cadence,double*out){
 if(n<80||dur<=0)return 0;
 int l=0,h=0;double e=cadence/dur,L=max(2.32,7.*e);
 for(int j=0;j<size;j++){
  double mid=ref+step*j;
  double *o=out+4*j;
  o[0]=o[1]=o[2]=o[3]=0.;
  while(l<n&&t[l]<mid-dur*L)l++;
  while(h<n&&t[h]<mid+dur*L)h++;
  if(h-l<8)continue;
  // Sums for [1,v,v^2] weighted projection of data and integrated template.
  double s0=0,s1=0,s2=0,s3=0,s4=0,t0=0,t1=0,t2=0,y0=0,y1=0,y2=0,tt=0,ty=0,yy=0;
  int left=0,right=0;double support=0;
  for(int i=l;i<h;i++){
   double v=(t[i]-mid)/dur,a=transit(v,e),z=v/L,b=y[i];
   if(v<-.68)left++;
   if(v>.68)right++;
   double zz=z*z;
   s0++;s1+=z;s2+=zz;s3+=z*zz;s4+=zz*zz;
   t0+=a;t1+=a*z;t2+=a*zz;
   y0+=b;y1+=b*z;y2+=b*zz;
   tt+=a*a;ty+=a*b;yy+=b*b;
   support+=a;
  }
  if(left<3||right<3||support*e<.31)continue;
  double A=s2*s4-s3*s3,B=s2*s3-s1*s4,C=s1*s3-s2*s2,F=s0*s4-s2*s2,G=s1*s2-s0*s3,H=s0*s2-s1*s1;
  double det=s0*A+s1*B+s2*C;if(det<=.00001)continue;
  double b0=(A*t0+B*t1+C*t2)/det,b1=(B*t0+F*t1+G*t2)/det,b2=(C*t0+G*t1+H*t2)/det;
  double d0=(A*y0+B*y1+C*y2)/det,d1=(B*y0+F*y1+G*y2)/det,d2=(C*y0+G*y1+H*y2)/det;
  double info=tt-(b0*t0+b1*t1+b2*t2);
  if(info<=.12)continue;
  double depth=(b0*y0+b1*y1+b2*y2-ty)/info;
  double var=pos(yy-d0*y0-d1*y1-d2*y2-depth*depth*info)/max(1.,s0-4);
  double rms=std::sqrt(var)/sig;
  o[0]=depth;o[1]=std::sqrt(info)/sig;o[2]=min(1.,support*e/.87);o[3]=rms;
 }
 return 1;
}
struct Hit { double score,p,epoch,dur,z,depth,n,n2,drop,chi,parity,leverage,minz,maxz,mincov,nc,rms,k,lo,hi;};
extern "C" int scan_k2(const double *a,int n,const int*s,int ns,double ref,double dt,
 double dur,double pmin,double pmax,double sign,int top,double*result){
 if(n<4||ns<2||pmin<1.1||pmin>=pmax)return 0;
 std::vector<std::array<int,2>> spans;
 int current=-1;
 for(int j=0;j<n;j++){
   if(!(a[5*j+1]>0))continue;
   if(current!=int(a[5*j+4])){
    current=int(a[5*j+4]);
    spans.push_back({j,j});
   }else spans.back()[1]=j;
 }
 if(spans.empty())return 0;
 std::vector<Hit> rows;
 double loP=pmin/dt,hiP=pmax/dt;
 for(int l=0;l<ns;l++){
  int u=s[l];
  for(int h=l+1;h<ns;h++){
   int v=s[h];if(v-u<loP)continue;
   int kmin=max(1,int(std::ceil((v-u)/hiP))),kmax=int((v-u)/loP);
   for(int k=kmin;k<=kmax;k++){
    double P=double(v-u)/k;

    int cnt=0,n2=0,camps=0,lastcamp=-1,first=-1,fin=-1;
    double W=0,B=0,zz=0,mx=-1e30,mn=1e30,wm=0,bm=0,bodd=0,wodd=0,maxw=0,cov=1,ss=0;
    // Long gaps between campaigns contain no constraints. Iterate only
    // through ranges that can contain nonzero inverse variance.
    for(const auto&span:spans){
    int j0=int(std::floor((span[0]-u-.50)/P)),j1=int(std::ceil((span[1]-u+.50)/P));
    for(int j=j0;j<=j1;j++){
     int ix=int(u+j*P+.5);if(ix<span[0]||ix>span[1])continue;
     const double*r=a+5*ix;
     double w=r[1];if(!(w>0))continue;
     double z=sign*r[0],cw=w*w;
     W+=cw;B+=w*z;zz+=z*z;
     if(z>mx){mx=z;wm=cw;bm=w*z;}
     mn=min(mn,z);maxw=max(maxw,cw);
     if(j&1){bodd+=z*w;wodd+=cw;}
     int camp=int(r[4]);cov=min(cov,r[2]);ss+=r[3]*r[3];
     if(z>=1.85){n2++;if(camp!=lastcamp)camps++;lastcamp=camp;}
     if(first<0)first=ix;fin=ix;cnt++;
    }
    }
    if(cnt<2||n2<2||B<=0||B*B<15.*W||wm>.997*W)continue;
    double z=B/std::sqrt(W),drop=(B-bm)/std::sqrt(W-wm);
    if(drop<=1.5)continue;
    double chi=pos(zz-z*z)/(cnt-1),parity=0,rms=std::sqrt(ss/cnt);
    if(wodd>.015*W&&wodd<.985*W)parity=(bodd-B*wodd/W)/std::sqrt(wodd*(1.-wodd/W));
    double score=.59*z+.41*drop-1.3*pos(std::sqrt(chi)-1.18)-.6*pos(std::abs(parity)-1.9)
                -.75*pos(-mn-1.4)-.75*pos(rms-1.7)-1.*pos(maxw/W-.65)-.55*(cov<.52);
    if(score<3.1)continue;
    rows.push_back({score,P*dt,ref+u*dt,dur,z,B/W,double(cnt),double(n2),drop,chi,parity,maxw/W,mn,mx,cov,double(camps),rms,double(k),ref+first*dt,ref+fin*dt});
   }
  }
 }
 std::sort(rows.begin(),rows.end(),[](const Hit&a,const Hit&b){return a.score>b.score;});
 std::vector<const Hit*> selected;
 for(int kind=0;kind<2;kind++){
  selected.clear();
  for(const auto&r:rows){
   if((r.n>2)!=kind)continue;
   bool found=false;
   for(auto b:selected){
    if(std::abs(r.lo-b->lo)<.67*dur&&std::abs(r.hi-b->hi)<.67*dur&&
        (kind==0||std::abs(r.p-b->p)<.6*dur)){found=true;break;}
    if(std::abs(r.p-b->p)<.07*dur&&std::abs(std::remainder(r.epoch-b->epoch,b->p))<.7*dur){found=true;break;}
   }
   if(found)continue;
   static_assert(sizeof(Hit)==20*sizeof(double));
   std::copy(reinterpret_cast<const double*>(&r),reinterpret_cast<const double*>(&r)+20,
             result+(kind*top+selected.size())*20);
   selected.push_back(&r);
   if(selected.size()>=unsigned(top))break;
  }
 }
 return int(rows.size());
}
