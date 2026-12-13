// Sparse period search. Each (time, duration) has a signed local depth and inverse error.
// Candidate seed pairs define possible integer cycle counts. Predicted centers sample
// all other available epochs. Include a separate two-epoch competition. No p-values.
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
#include <cstdint>
#include <limits>
using std::max;using std::min;
struct Bin { float z=0,w=0,good=0;int sec=-1; };
using Row=std::array<double,19>;
extern "C" int scan(const double* input,int n,const int* seeds,int ns,
                    double pmin,double pmax,double sign,double dt,double dur,
                    int capacity,double* out) {
  if(n<2||ns<2||dt<=0||dur<=0||pmin<=dur||pmax<pmin)return 0;
  double ref=input[0];
  int size=(int)std::lround((input[5*(n-1)]-ref)/dt)+4;
  if(size<5||size>4000000)return -1;
  std::vector<Bin> M(size);
  std::vector<int> ix(n);
  for(int i=0;i<n;i++){
    int j=int((input[i*5]-ref)/dt+.5);
    if(j<0||j>=size)return -2;
    ix[i]=j;
    M[j]={float(sign*input[i*5+1]),float(input[i*5+2]),float(input[i*5+3]),int(input[i*5+4])};
  }
  // A compact lookup jumps over gaps between visits. One entry per 512 samples.
  constexpr int block=512;
  std::vector<int> lead(size/block+3,size);
  for(int i=0;i<n;i++)lead[ix[i]/block]=min(lead[ix[i]/block],ix[i]);
  for(int i=size/block;i>=0;i--)lead[i]=min(lead[i],lead[i+1]);
  int nr=0;
  double fmin=pmin/dt,fmax=pmax/dt;
  // Period shifts from intervals between two local extrema are noisier
  // for very short separations. Use the strongest, widely separated pairs first.
  for(int a=0;a<ns;a++){
    int u=ix[seeds[a]];
    if(M[u].w<=0)continue;
    for(int b=a+1;b<ns;b++){
      int v=ix[seeds[b]];
      if(v-u<fmin||M[v].w<=0)continue;
      int kmin=max(1,int(std::ceil((v-u)/fmax)));
      int kmax=int(std::floor((v-u)/fmin));
      Row best[3]={}; double rank[3]={0,0,0};
      for(int k=kmin;k<=kmax;k++){
        double P=double(v-u)/k;
        int lo=int(std::ceil((-u-.49)/P)),hi=int(std::floor((size-.51-u)/P));
        double A=0.,W=0.,sq=0.,maxz=-1e8,strongA=0.,strongW=0.,mn=1e10 ,maxweight=0.;
        double odd=0.,oddw=0.,mincov=1.;
        int cnt=0,hi2=0,hi3=0,epochs=0,full=0,last=-1;
        double eff=0;
        for(int j=lo;j<=hi;j++){
          int at=int(u+j*P+.5);
          if(at<0||at>=size)continue;
          const Bin &r=M[at];
          if(!(r.w>0.f)){
            if(lead[at/block]>at+P){
              // Skip to one sample before the next possible valid center.
              j+=std::max(0,int((lead[at/block]-at-1.)/P));
            }
            continue;
          }
          double z=r.z,w=r.w;
          A+=z*w; W+=w*w; sq+=z*z; eff+=r.good;
          mincov=min(mincov,double(r.good));
          if(z>maxz){maxz=z;strongA=z*w;strongW=w*w;}
          maxweight=max(maxweight,w*w);
          mn=min(mn,z);
          if(z>2.0){
            hi2++;if(r.sec!=last){last=r.sec;epochs++;}
            if(r.good>=.78f)full++;
          }
          if(z>3.)hi3++;
          if((j&1)==1){odd+=z*w;oddw+=w*w;}
          ++cnt;
        }
        if(hi2<2||cnt<2||A<=0.||W<=0.||A*A<16.*W||strongW>.999*W)continue;
        double z=A/std::sqrt(W),drop=(A-strongA)/std::sqrt(W-strongW);
        double chi=max(0.,sq-z*z)/(cnt-1);
        double parity=oddw>.001*W&&oddw<.999*W?(odd-A*oddw/W)/std::sqrt(oddw*(1.-oddw/W)):0.;
        // Downweight anomalous transits and require recurrence. Keep two-event
        // and broader folded signals separately, including periods with gaps.
        double score=.62*z+.38*drop-1.12*max(std::sqrt(chi)-1.18,0.)
                    -.38*max(-mn-1.7,0.)-.38*max(std::abs(parity)-2.,0.)
                    -.40*(full<2)-.35*(epochs<2)-.9*max(maxweight/W-.60,0.);
        int mode=cnt==2?0:(hi2>=3?2:1);
        if(score>rank[mode]){
          rank[mode]=score;
          best[mode]={score,P*dt,u*dt+ref,dur,z,drop,chi,A/W,double(cnt),double(hi2),double(hi3),double(epochs),maxz,mn,parity,double(full),eff,mincov,double(k)};
        }
      }
      for(int j=0;j<3;j++)if(rank[j]>0.){
        if(nr>=capacity)return -3;
        std::copy(best[j].begin(),best[j].end(),out+nr*19);nr++;
      }
    }
  }
  return nr;
}
