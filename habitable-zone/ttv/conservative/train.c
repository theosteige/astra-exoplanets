/* Finite-cadence matched-filter search. Period/epoch in half cadences, centered at n/2.
   Offsets at epoch index m are A*sin(2*pi*m*(k*P/Pin-j))+B*cos(...).
   This timing model is deliberately phenomenological. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define COLUMNS 16
#define CAP 510
#define TAU 6.28318530717958647692528677
typedef struct {double sig,prec,plain;int hi,lo;} Sample;
typedef struct {int n,m0;double delta[CAP];} Clock;
static inline int clock_offsets(Clock*clk,int n,double p,double a,double b,int j,int k,double pin){
    int h=(int)(.5*n/p)+2;clk->m0=-h;clk->n=2*h+1;
    if(clk->n>=CAP)return 0;
    double r=0.;
    if(k){
        r=p*k/pin-j;
        if(j>0&&(fabs(r/j)>(abs(j-k)==1?.0350001:.0160001)||n/p*fabs(r)<.52||n/p<5.1))return 0;
        if(j==0&&(n/p<6.1||n/p*fabs(r)<.56))return 0;
    }
    for(int i=0;i<clk->n;i++){
        int m=clk->m0+i;
        double t=.5*n+.5+p*m;
        if(k)t+=a*sin(TAU*m*r)+b*cos(TAU*m*r);
        clk->delta[i]=t;
    }
    return 1;
}
static inline void one(Sample*x,int n,Clock*clk,double e,double p,double a,double b,int j,int k,double pin,int target,double*pos,double*neg){
    double sum=0.,v=0.,maxplus=0.,maxminus=0.,varplus=0.,varminus=0.,plain=0.;
    int hits=0,lo=0,hi=0;
    for(int i=0;i<clk->n;i++){
        double q=clk->delta[i]+e;
        if(q<0. || q>=n)continue;
        const Sample t=x[(int)q];
        if(t.prec<=0.)continue;
        ++hits;sum+=t.sig;plain+=t.plain;v+=t.prec;hi+=t.hi;lo+=t.lo;
        if(t.sig>maxplus){maxplus=t.sig;varplus=t.prec;}
        if(-t.sig>maxminus){maxminus=-t.sig;varminus=t.prec;}
    }
    if(hits<(k?(j?5:6):3)||v<=0.)return;
    int s=sum>=0.?1:-1;
    if(target&&s!=target)return;
    double*m=s>0?pos:neg;
    double peak=s>0?maxplus:maxminus,pm=s>0?varplus:varminus;
    int support=s>0?hi:lo;
    if(support<2||v<=pm||fabs(sum)<=peak)return;
    double raw=fabs(sum)/sqrt(v);
    if(raw<2.9)return;
    double second=(fabs(sum)-peak)/sqrt(v-pm);
    double z=.78*raw+.22*second;
    if(z<=m[0])return;
    m[0]=z;m[1]=p;m[2]=e;m[3]=a;m[4]=b;m[5]=j;m[6]=k;m[7]=pin;
    m[8]=raw;m[9]=second;m[10]=plain*s/sqrt(v);m[11]=plain*s/v;
    m[12]=1./sqrt(v);m[13]=hits;m[14]=support;m[15]=s;
}
static Sample *samples(const double*z,const double*w,int n){
    Sample*x=malloc((size_t)n*sizeof(Sample));if(!x)return NULL;
    for(int i=0;i<n;i++){
        x[i].sig=fmax(-8.5,fmin(z[i],8.5))*w[i];x[i].plain=z[i]*w[i];x[i].prec=w[i]*w[i];x[i].hi=(z[i]>=1.30);x[i].lo=(z[i]<=-1.30);
    }
    return x;
}
typedef struct {float num,den;} Fast;
/* A contiguous approximate fold nominates phases. Recheck on the original
   grid and refine using double precision. The proposal threshold is symmetric. */
static inline void sum_rows(Fast *restrict q,const Fast *restrict x,int count){
    for(int i=0;i<count;i++){
        q[i].num+=x[i].num;
        q[i].den+=x[i].den;
    }
}
/* bins are logarithmic in mean period, plus four sectors of reference phase */
int64_t grid(const double*z,const double*w,int n,double lo,double hi,double width,int j,int k,double pin,int bins,double*out){
    Sample*x=samples(z,w,n);if(!x)return -1;
    const double range=log(hi/lo);
    int smooth=k&&!j;
    int jump=(int)((smooth?.30:.225)*width+.5);if(jump<1)jump=1;
    int len=(n+jump-1)/jump,buffer=(int)ceil(hi/jump)+2;
    Fast*f=malloc((size_t)len*sizeof(Fast));Fast*acc=malloc((size_t)buffer*sizeof(Fast));
    if(!f||!acc){free(f);free(acc);free(x);return -1;}
    for(int i=0;i<len;i++){f[i].num=(float)x[i*jump].sig;f[i].den=(float)x[i*jump].prec;}
    int nper=(int)ceil(range*n/((smooth?.37:.25)*width));if(nper<1)nper=1;
    Clock clk;int64_t trials=0;
    for(int ip=0;ip<=nper;ip++){
        double p=lo*exp(range*ip/nper);
        int b0=ip*bins/(nper+1),phases=(int)ceil(p/jump);
        for(int r=0;r<(smooth?8:k?16:1);r++){
            double angle=(r%8)*(TAU/8.)+(r>=8?TAU/16.:0.);
            double amp=smooth?fmin(.012*p,width*.68):k?fmin(.018*p,width*(r<8?.46:1.05)):0.;
            double a=amp*cos(angle),b=amp*sin(angle);
            if(!clock_offsets(&clk,n,p,a,b,j,k,pin))continue;
            memset(acc,0,(size_t)phases*sizeof(Fast));
            for(int ir=0;ir<clk.n;ir++){
                int offset=(int)floor((clk.delta[ir]-.5-.5*p)/jump+.5);
                int start=offset<0?-offset:0;
                int end=phases;
                if(end>len-offset)end=len-offset;
                if(end>start)sum_rows(acc+start,f+(start+offset),end-start);
            }
            for(int h=0;h<phases;h++){
                float signal=acc[h].num,scale=acc[h].den;
                if(signal*signal<=15.4f*scale)continue;
                double e=h*jump-.5*p;
                double*m=out+((b0*4+4*h/phases)*2)*COLUMNS;
                one(x,n,&clk,e,p,a,b,j,k,pin,0,m,m+COLUMNS);
            }
            trials+=phases;
        }
    }
    free(f);free(acc);free(x);return trials;
}
void refine(const double*z,const double*w,int n,double lo,double hi,double width,int num,double*out){
    Sample*x=samples(z,w,n);if(!x)return;
    Clock clk;
    for(int i=0;i<num;i++){
        double*m=out+i*COLUMNS;int j=(int)m[5],k=(int)m[6],s=(int)m[15];double pin=m[7];
        for(int it=0;it<3;it++){
            double y[COLUMNS];memcpy(y,m,sizeof(y));
            double d=width*(it==0?.084:it==1?.036:.016);
            int spread=k?1:0;
            for(int aa=-spread;aa<=spread;aa++)for(int bb=-spread;bb<=spread;bb++){
                double a=y[3]+aa*d*2.2,b=y[4]+bb*d*2.2;
                if(k&&hypot(a,b)>fmin((j?1.38:1.05)*width,(j?.022:.012)*y[1]))continue;
                for(int v=-3;v<=3;v++){
                    double p=y[1]+v*d*y[1]/n;
                    if(p<lo||p>hi||!clock_offsets(&clk,n,p,a,b,j,k,pin))continue;
                    for(int u=-3;u<=3;u++)one(x,n,&clk,y[2]+u*d,p,a,b,j,k,pin,s,m,m);
                }
            }
        }
    }
    free(x);
}
/* Broad-map and exact-map peaks are compared on the original-width map.
   All parameters are bounded, including the final local frequency refinement.
   One seed contributes at most one peak of its own sign. */
static inline int modal(const double n,const double p,const double rate){
    return rate>=.66&&rate<=5.81&&p*rate<=.25*n;
}
int64_t warp(const double*z,const double*w,int n,double lo,double hi,double width,int num,const double*seed,double*out){
    Sample*x=samples(z,w,n);if(!x)return -1;
    Clock clk;int64_t count=0;
    for(int i=0;i<num;i++){
        const double*v=seed+i*COLUMNS;
        double*m=out+i*COLUMNS;int s=(int)v[15]; double p=v[1];
        if(n/p<6.1)continue;
        for(int freq=0;freq<=20;freq++){
            double rate=.7+freq*.25,S=n/rate;
            if(!modal(n,p,rate))continue;
            for(int j=0;j<16;j++){
                double ang=(j%8)*TAU/8.+(j>=8?TAU/16.:0.);
                double amp=fmin(width*(j<8?.35:.79),.012*p);
                double a=amp*cos(ang),b=amp*sin(ang);
                if(!clock_offsets(&clk,n,p,a,b,0,1,S))continue;
                for(int u=-1;u<=1;u++){
                    one(x,n,&clk,v[2]+u*.25*width,p,a,b,0,1,S,s,m,m);count++;
                }
            }
        }
        if(!m[0])continue;
        for(int it=0;it<4;it++){
            double y[COLUMNS];memcpy(y,m,sizeof(y));
            double d=width*(it==0?.133:it==1?.072:it==2?.038:.017);
            double dc=it==0?.135:it==1?.075:it==2?.042:.02;
            for(int l=-1;l<=1;l++){
                double rate=n/y[7]+dc*l,S=n/rate;
                for(int u=-1;u<=1;u++)for(int h=-1;h<=1;h++){
                    double a=y[3]+u*d*1.5,b=y[4]+h*d*1.5;
                    for(int j=-2;j<=2;j++){
                        double p=y[1]*(1.+j*d*1.10/n);
                        if(p<lo||p>hi||!modal(n,p,rate))continue;
                        if(hypot(a,b)>fmin(width*1.05,.012*p)||hypot(a,b)<.18*width)continue;
                        if(!clock_offsets(&clk,n,p,a,b,0,1,S))continue;
                        for(int c=-1;c<=1;c++){
                            one(x,n,&clk,y[2]+c*d,p,a,b,0,1,S,s,m,m);count++;
                        }
                    }
                }
            }
        }
    }
    free(x);return count;
}
