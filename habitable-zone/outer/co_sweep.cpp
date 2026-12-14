// Fast signed stacking of local transit estimates. Coordinate unit is one time bin.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
struct acc {float u,w,high,low;};
extern "C" long long spectrum(int size,const float *sw,int np,const double *pers,int skip,double *res){
    int largest=int(*std::max_element(pers,pers+np))+2;
    std::vector<acc> bins(largest);
    std::vector<unsigned short> n(largest);
    long long profiles=0;
    for(int i=0;i<np;i++){
        double period=pers[i];
        int m=int(std::round(period));
        std::fill(bins.begin(),bins.begin()+m,acc{0.,0.,0.,0.});
        std::fill(n.begin(),n.begin()+m,0);
        for(double first=0.;first<size;first+=period){
            int b=int(std::round(first));int width=std::min(size-b,m);
            for(int x=0;x<width;x++){
                float u=sw[2*(x+b)],w=sw[2*(x+b)+1];auto &d=bins[x];
                d.u+=u;d.w+=w;d.high=std::max(d.high,u);d.low=std::min(d.low,u);n[x]+=(w>0);
            }
        }
        double *p=res+24*i;std::fill(p,p+24,0.);
        for(int j=0;j<m;j++){
            auto &q=bins[j];if(n[j]<3||q.w<=0.)continue;
            ++profiles;
            bool dip=q.u>0.;double t=dip?1.:-1.,s=t*q.u/std::sqrt(q.w),hi=dip?q.high:-q.low;
            if(hi>.64*t*q.u)continue;
            double *k=p+(dip?0:12);
            if(s<=k[6])continue;
            int distance=std::abs(j-int(k[1]));bool close=std::min(distance,m-distance)<skip;
            if(s>k[0]){
                if(!close)std::copy(k,k+6,k+6);
            }else if(close)continue;
            else k+=6;
            k[0]=s;k[1]=j;k[2]=q.u/q.w;k[3]=1./std::sqrt(q.w);k[4]=n[j];k[5]=hi/(t*q.u);
        }
    }
    return profiles;
}
