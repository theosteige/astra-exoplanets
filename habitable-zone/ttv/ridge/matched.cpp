// Exposure-integrated templates under a projected local affine baseline.
// Input y is positive for a dip. All scoring is invariant under y -> -y,
// sign -> -sign, and uses the complete set of covered visits for each period.
#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
struct Cell {float z,w;};
struct Span {int start,end,sec;};
struct Sums {double x,x2,y,xy,y2;};
static inline double trap(double t,double h,double g) {
    double a=std::abs(t),v=std::max(h-a,0.);
    double val=(v>=g)?a:h-.5*g-.5*v*v/g;
    return std::copysign(val,t);
}
extern "C" void series(const double* t,const double* y,int n,
          double exposure,double sigma,double width,double frac,
          double origin,double step,int len,Cell* out){
    double h=width*.5,ing=frac*width,e=.5*exposure,R=3.55*width;
    std::vector<Sums> I(n+1);
    for(int i=0;i<n;i++){
        double x=t[i]-t[0];auto a=I[i];
        I[i+1]={a.x+x,a.x2+x*x,a.y+y[i],a.xy+x*y[i],a.y2+y[i]*y[i]};
    }
    int k[6]={};
    for(int j=0;j<len;j++){
        double tc=origin+j*step;
        double bounds[]={tc-R,tc-.77*width,tc-h-e,tc+h+e,tc+.77*width,tc+R};
        for(int i=0;i<6;i++){while(k[i]<n&&t[k[i]]<bounds[i])k[i]++;}
        int l=k[0],r=k[5];int m=r-l;
        if(m<9||k[1]-l<2||r-k[4]<2||k[3]<=k[2]||k[4]-k[1]<.5*width/exposure)continue;
        if(std::min(k[1]-l,r-k[4])<.74*width/exposure)continue;
        double mx=(I[r].x-I[l].x)/m,my=(I[r].y-I[l].y)/m;
        double sxx=I[r].x2-I[l].x2-m*mx*mx;
        if(sxx<1.e-12)continue;
        double b=(I[r].xy-I[l].xy-m*mx*my)/sxx;
        double sum=0.,sq=0.,xy=0.,sy=0.;
        for(int i=k[2];i<k[3];i++){
            double dx=t[i]-tc;
            double a=(trap(dx+e,h,ing)-trap(dx-e,h,ing))/exposure;
            double xx=t[i]-t[0]-mx;
            sum+=a;sq+=a*a;xy+=a*xx;sy+=a*(y[i]-my-b*xx);
        }
        if(sum<.49*width/exposure)continue;
        double w=sq-sum*sum/m-xy*xy/sxx;
        if(w<.12*width/exposure)continue;
        // Inflate errors in high-residual windows. Remove the fitted trapezoid before
        // taking its variance, so a real signal does not downweight itself.
        double rss=I[r].y2-I[l].y2-m*my*my-b*b*sxx-sy*sy/w;
        double scale=std::sqrt(std::max(sigma*sigma,rss/(1.42*(m-3))));
        double root=std::sqrt(w);
        out[j].z=sy/(root*scale);out[j].w=root/scale;
    }
}
extern "C" int recurrent(const Cell* y,const Span* parts,int ns,const int* seeds,int m,
          double lo,double hi,double sign,double dlim,double *out){
    int count=0;
    for(int ia=0;ia<m;ia++)for(int ib=ia+1;ib<m;ib++){
        int u=seeds[ia],v=seeds[ib],delta=v-u;
        int f=std::max(1,int(std::ceil(delta/hi))),h=int(delta/lo);
        double best=0.,bp=0.;
        double* r=out+16*count;
        for(int k=f;k<=h;k++){
            double p=double(delta)/k;
            double wy=0,wt=0,sq=0,ma=-1.e99,ca=0,cw=0,minz=1000,maxz=-1000;
            int n=0,active=0,hits=0,npos=0;
            for(int a=0;a<ns;a++){
                const Span& s=parts[a];
                int j0=int(std::ceil((s.start-.5-u)/p));
                double x=u+j0*p;
                bool cover=false,pos=false;
                for(;x<s.end-.5;x+=p){
                    int j=int(std::floor(x+.5));
                    if(j<s.start||j>=s.end)continue;
                    double w=y[j].w;
                    if(!(w>0))continue;
                    double z=std::clamp(sign*y[j].z,-9.,9.);
                    if(z>1.72){hits++;pos=true;}
                    minz=std::min(minz,z);maxz=std::max(maxz,z);
                    double t=z*w;
                    if(t>ma){ma=t;ca=t;cw=w*w;}
                    wy+=t;wt+=w*w;sq+=z*z;n++;cover=true;
                }
                npos+=pos;active+=cover;
            }
            if(!(wt>0)||wy<=0||n<2||npos<2||hits<2)continue;
            if(n==2&&(minz<2.85||maxz<3.25))continue;
            double z=wy/std::sqrt(wt);
            if(z<4.30)continue;
            double depth=wy/wt,drop=(wy-ca)/std::sqrt(std::max(wt-cw,1.e-15));
            if(drop<1.8)continue;
            double chi=std::max(0.,sq-z*z)/(n-1);
            double rel=std::sqrt(depth/dlim);
            // A soft penalty keeps high-amplitude events visible for alias controls.
            double merit=.73*z+.27*drop-.85*std::max(0.,std::sqrt(chi)-1.14)
                       -.36*std::max(0.,-minz-2.15)-.23*(n==2)
                       -.60*std::min(1.7,std::max(0.,rel-1.));
            if(merit<=best)continue;
            best=merit;bp=p;
            r[0]=u;r[1]=v;r[2]=k;r[3]=p;r[4]=z;r[5]=drop;r[6]=merit;r[7]=depth;
            r[8]=chi;r[9]=n;r[10]=hits;r[11]=active;r[12]=maxz;r[13]=minz;
            r[14]=npos;r[15]=1./std::sqrt(wt);
        }
        if(bp>0)count++;
    }
    return count;
}
