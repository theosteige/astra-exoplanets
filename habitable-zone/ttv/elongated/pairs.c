/* Search and refine folded trains of locally fitted transit shapes. Single-threaded. */
#include <math.h>
#include <stddef.h>
#define COLS 10
static inline double score(const double*z,const double*w,int n,double p,double epoch,int sign,double *out){
    double t=epoch-floor(epoch/p)*p;
    double s=0,v=0,m=0,vm=0,unclipped=0;
    int num=0,high=0;double low_z=1e16;
    for(;t<n-.5;t+=p){
        int j=(int)(t+.5);
        if(j<0||w[j]<=0)continue;
        double a=z[j]*sign,wt=w[j],b=(a<-9?-9:a>9?9:a)*wt;
        num++;high+=a>1.3;low_z=fmin(low_z,a);
        if(b>m){m=b;vm=wt*wt;}
        s+=b;v+=wt*wt;unclipped+=a*wt;
    }
    if(num<2||high<2||v<=vm||s<=m)return 0.;
    double raw=s/sqrt(v),loo=(s-m)/sqrt(v-vm);
    if(num==2 && low_z<3.5)return 0.;
    double rank=.68*raw+.32*loo-(num==2?.18:0.);
    if(rank>out[0]){
        out[0]=rank;out[1]=p;out[2]=epoch;out[3]=raw;out[4]=loo;
        out[5]=num;out[6]=high;out[7]=unclipped/sqrt(v);out[8]=unclipped/v;out[9]=1./sqrt(v);
    }
    return rank;
}
void pairs(const double*z,const double*w,int n,const int*ix,int n1,int n2,double lo,double hi,double gap,int sign,int bins,double*out){
    double diff=(1./lo-1./hi);
    for(int i=0;i<n1;i++){
        for(int j=i+1;j<n2;j++){
            double a=ix[i],b=ix[j],d=fabs(a-b);
            if(d<gap)continue;
            int first=(int)ceil(d/hi),last=(int)(d/lo);
            for(int q=first;q<=last;q++){
                double p=d/q;
                int bin=(int)((.5*(1./lo-q/d)/diff+.5*(p-lo)/(hi-lo))*bins);
                if(bin<0)bin=0;
                if(bin>=bins)bin=bins-1;
                double *best=out+(i*bins+bin)*COLS;
                score(z,w,n,p,a,sign,best);
            }
        }
    }
}
void refine(const double*z,const double*w,int n,int count,double lo,double hi,double wid,int sign,double*out){
    for(int r=0;r<count;r++){
        double *best=out+r*COLS;
        for(int b=0;b<3;b++){
            double p=best[1],epoch=best[2];
            epoch+=round((.5*n-epoch)/p)*p;
            double scale=wid*(b==0?.195:b==1?.063:.024);
            for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++){
                double pd=p+i*scale*2.*p/n;
                if(pd>=lo&&pd<=hi)score(z,w,n,pd,epoch+j*scale,sign,best);
            }
        }
    }
}
