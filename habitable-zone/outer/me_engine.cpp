// Enumerate orbital cycles between distinct nightly events. One sum per predicted night.
// This is a discovery ranking statistic and does not compute a false-alarm probability.
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <array>
#include <queue>
#include <cstdint>
using namespace std;
namespace {
struct Bin{float z,w;};
struct Fit{
  double score,t0,p;
  int i,j,cycles,n,r2,n3,rev;
  double z,depth,error,dom,chi,loo;
  bool operator<(const Fit &other)const{return score>other.score;}
};
}
extern "C" long long findloops(
    int n,int *ix,double *z,double *weight,int na,int *anchors,
    int sign,double lo,double hi,double bins,double width,int keep,double *out) {
    if(n<1||na<2||hi<=lo)return 0;
    int left=ix[0],right=ix[n-1];
    std::vector<Bin> m(right-left+1,{0.,0.});
    for(int i=0;i<n;i++)m[ix[i]-left]={float(sign*z[i]),float(1.e3*weight[i])};
    std::priority_queue<Fit> top;
    long long ntrials=0;
    for(int u=0;u<na;u++)for(int v=u+1;v<na;v++){
      const int ai=anchors[u],aj=anchors[v];
      const int a=ix[ai]-left,b=ix[aj]-left;
      const double dt=(b-a)/bins;
      if(dt<lo)continue;
      const int n0=std::max(1,int(ceil(dt/hi))),n1=int(floor(dt/lo));
      for(int q=n0;q<=n1;q++){
        const double period=dt/q,step=(b-a)/double(q);
        ntrials++;
        const int first=int(floor(a/step)),last=int(floor((right-left-a)/step));
        double sw=0.,sum=0.,full=0.,chi=0.,strong=0.,maxpos=0.,maxposw=0.;
        int ne=0,r2=0,n3=0,rev=0;
        for(int k=-first;k<=last;k++){
          const Bin &r=m[int(a+k*step+.5)];
          if(r.w<=0.f)continue;
          const double w=r.w*r.w,v=r.z;
          const double inc=min(5.,max(-5.,v))*r.w;
          sum+=inc;full+=v*r.w;sw+=w;chi+=v*v;
          if(w>strong)strong=w;
          if(inc>maxpos){maxpos=inc;maxposw=w;}
          ne++;r2+=v>=2.;n3+=v>=3.;rev+=v<=-3.;
        }
        if(ne<3||r2<2||sw<=0.||sum<=0.)continue;
        const double err=1./sqrt(sw),clip=sum*err;
        if(clip<3.75)continue;
        const double reduced=(sw>maxposw)?(sum-maxpos)/sqrt(sw-maxposw):0.;
        if(reduced<1.7)continue;
        const double score=clip+.20*min(clip,reduced);
        if(int(top.size())>=keep&&top.top().score>=score)continue;
        const double raw=full*err;
        if(int(top.size())>=keep)top.pop();
        top.push({score,ix[ai]/bins,period,ai,aj,q,ne,r2,n3,rev,raw,sign*full/sw*1.e3,err*1.e3,strong/sw,chi-raw*raw,reduced});
      }
    }
    int j=int(top.size());
    while(!top.empty()){
      Fit p=top.top();top.pop();double *r=out+(--j)*16;
      r[0]=p.score;r[1]=p.t0;r[2]=p.p;r[3]=p.i;r[4]=p.j;r[5]=p.cycles;r[6]=p.n;r[7]=p.r2;r[8]=p.n3;r[9]=p.rev;
      r[10]=p.z;r[11]=p.depth;r[12]=p.error;r[13]=p.dom;r[14]=p.chi;r[15]=p.loo;
    }
    return ntrials;
}
