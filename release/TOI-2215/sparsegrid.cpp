// Match sparse transit-like features to all integer cycle counts. Native
// local slopes and box information are computed in sparsegrid.py. All
// expected epochs with available exposure are included in the matched sum.
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdint>
struct Input {double norm, rootw, edge, sec;};
extern "C" int sparse(const Input* bins,int n, const int* ix,int nseed, double pmin,double pmax,double sign,
                      int mintr,int cap, double* result){
  int nout=0;
  for(int a=0;a<nseed;a++){
    int u=ix[a];
    for(int b=a+1;b<nseed;b++){
      int v=ix[b];int lo=std::max(1,(int)std::ceil((v-u)/pmax));
      int hi=(int)std::floor((v-u)/pmin);
      double best=0.;
      for(int k=lo;k<=hi;k++){
        double P=double(v-u)/k;
        int first=(int)std::ceil((-u-0.49)/P);
        int last=(int)std::floor((n-0.51-u)/P);
        double dg=0.,wt=0.,sq=0.,m=0.,bestnum=0.,bestw=0.,maxz=-1.e10,weak=1.e10;
        int count=0,strong=0,clear=0,ntr=0,epochs=0,sec=-1,hi3=0,hi5=0;
        double offset=0.;
        for(int j=first;j<=last;j++){
          int i=(int)std::lround(u+j*P);
          if(i<0||i>=n||bins[i].rootw<=0)continue;
          double w=bins[i].rootw;
          double z=bins[i].norm*sign;
          if(z>2.0){++ntr;if(bins[i].edge>=1)++clear;}
          if(z>3.0){
            ++strong;
            if(int(bins[i].sec)!=sec){sec=int(bins[i].sec);++epochs;}
          }
          if(z>4.0)++hi3;
          if(z>5.0)++hi5;
          dg+=z*w;wt+=w*w;sq+=z*z;
          if(z>maxz){maxz=z;bestnum=z*w;bestw=w*w;}
          weak=std::min(weak,z);
          ++count;
        }
        if(strong<mintr||count<mintr||wt<=0.||dg<=0.||epochs<2)continue;
        double z=dg/std::sqrt(wt);
        double drop=(dg-bestnum)/std::sqrt(std::max(1.e-6,wt-bestw));
        double chi=std::max(0.,sq-z*z)/std::max(1,count-1);
        // A ranking score only. Favor signals which recur outside the
        // strongest event, with no large depth inconsistencies.
        double rate=0.48*z+0.52*drop-0.85*std::max(std::sqrt(chi)-1.15,0.)
          -0.42*std::max(0.,-weak-1.5)-0.6*(clear==0);
        if(rate<=best)continue;
        if(nout>=cap)return -1;
        best=rate;
        double* r=result+nout*17;
        r[0]=u;r[1]=v;r[2]=k;r[3]=P;r[4]=z;r[5]=drop;r[6]=chi;r[7]=rate;
        r[8]=count;r[9]=strong;r[10]=epochs;r[11]=clear;r[12]=maxz;r[13]=weak;
        r[14]=dg/wt;r[15]=hi3;r[16]=hi5;
      }
      if(best>0.)++nout;
    }
  }
  return nout;
}

