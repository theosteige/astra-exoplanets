// Exact-cycle phase scan on a common, integer stride within each candidate period.
// Sum scalar products onto ~24 minute or finer bins, resetting the stride at each cycle.
// Each trial's period remains continuous. Compute outlier statistics only in its tail.
#include <algorithm>
#include <vector>
#include <cmath>
#include <cstring>
#include <cstdint>
struct Cell {float z,w;};
struct Span {int start,end,sec;};
struct Field {float a,b,n;};
struct Segment {int start,end,offset;};
extern "C" void dense(const Cell *y,const Span *blocks,int count,const double *periods,
                       int np,double step,double *out){
 int stride=std::max(1,(int)std::round(step));
 int len=blocks[count-1].end;
 int pitch=(len+stride-1)/stride+1;
 // k -> k/stride + (k%stride)*pitch puts neighboring phase points together.
 std::vector<float> columnA(pitch*stride),columnB(pitch*stride),columnN(pitch*stride);
 for(int b=0;b<count;b++){
  for(int i=blocks[b].start;i<blocks[b].end;++i){
   const auto& c=y[i];int at=i/stride+(i%stride)*pitch;
   columnA[at]=std::clamp(c.z,-7.f,7.f)*c.w;
   columnB[at]=c.w*c.w;columnN[at]=c.w>0.f;
  }
 }
 int capacity=std::ceil(periods[np-1]/stride)+2;
 std::vector<float> a(capacity),b(capacity),n(capacity);
 std::vector<Segment> list;
 for(int j=0;j<np;j++){
  double p=periods[j];
  int nphase=(int)std::ceil(p/stride);
  std::fill_n(a.data(),nphase,0.f);std::fill_n(b.data(),nphase,0.f);std::fill_n(n.data(),nphase,0.f);
  list.clear();
  for(int s=0;s<count;s++){
   int first=blocks[s].start,last=blocks[s].end;
   int k0=(int)std::floor((first-.5)/p),k1=(int)std::floor((last-.5)/p);
   for(int k=k0;k<=k1;k++){
    int offset=(int)std::floor(k*p+.5);
    int lo=std::max(0,(first-offset+stride-1)/stride);
    int hi=std::min(nphase,(last-offset+stride-1)/stride);
    if(hi<=lo)continue;
    int i=offset+lo*stride;
    int base=i/stride+(i%stride)*pitch-lo;
    list.push_back({lo,hi,base});
    for(int q=lo;q<hi;q++){
      a[q]+=columnA[base+q];b[q]+=columnB[base+q];n[q]+=columnN[base+q];
    }
   }
  }
  for(int q=0;q<nphase;++q){
   if(a[q]*a[q]<=17.f*b[q]||n[q]<3.f)continue;
   int inv=a[q]<0;float sign=inv?-1.f:1.f;
   double peak=0.,sq_peak=0.;
   for(const auto& site:list){
    if(q<site.start||q>=site.end)continue;
    int i=site.offset+q;
    if(sign*columnA[i]>peak){peak=sign*columnA[i];sq_peak=columnB[i];}
   }
   if(b[q]<=sq_peak)continue;
   double z=std::abs(a[q])/std::sqrt(b[q]);
   double drop=(std::abs(a[q])-peak)/std::sqrt(b[q]-sq_peak);
   if(drop<2.2)continue;
   double score=.76*z+.24*drop;
   double* r=out+(2*j+inv)*8;
   if(score<=r[0])continue;
   r[0]=score;r[1]=z;r[2]=drop;r[3]=q*stride;
   r[4]=std::abs(a[q])/b[q];r[5]=1./std::sqrt(b[q]);r[6]=n[q];r[7]=nphase;
  }
 }
}
