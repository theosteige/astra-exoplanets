// One discovery campaign. Fold all supported phases, selecting neither the
// dates nor the signs of events in advance. Scores are exploratory ranks.
#include <algorithm>
#include <cmath>
#include <vector>
namespace {
using std::min;
using std::max;
using std::abs;
struct Point {double z,w;};
struct Fit {
    double rating,period,epoch,duration,sign,z,n,drop,chi,odd,peak,weakest,depth,err,cycles,strong;
};
struct Extreme {double z=-1e30,b=0.,w=0.;};
struct Stats {
    double b=0.,w=0.,sq=0.,odd_b=0.,odd_w=0.;
    Extreme pos,neg;
    int n=0,good=0,bad=0,first=-1,last=-1;
    void add(const Point& a,int k){
        if(a.w<=0.)return;
        double x=a.z*a.w,y=a.w*a.w;
        b+=x;w+=y;sq+=a.z*a.z;
        if(a.z>pos.z)pos={a.z,x,y};
        if(-a.z>neg.z)neg={-a.z,-x,y};
        if(first<0)first=k;
        last=k;
        if(k%2){odd_b+=x;odd_w+=y;}
        good+=a.z>1.5;
        bad+=a.z< -1.5;
        ++n;
    }
};
bool order(const Fit& a,const Fit& b){
    if(a.rating!=b.rating)return a.rating>b.rating;
    if(a.period!=b.period)return a.period<b.period;
    return a.epoch<b.epoch;
}
}
extern "C" int single_fold(const Point* x,int n,double start,double step,
                           double dur,double low,double high,int keep,Fit* out,
                           double* counters){
    if(n<100||step<=0.||dur<=step||low<=2*dur||high<=low||keep<1)return -1;
    std::vector<Fit> fits[2];
    const double span=(n-1)*step;
    double np=0.,nf=0.,ne=0.;
    // Bounded accumulated timing drift per period step. Sample phases on
    // the same grid or with 0.30 transit duration spacing, whichever is coarser.
    for(double p=low;p<=high;p*=1.+.38*dur/span){
        ++np;
        const int count=std::max(3,int(std::ceil(p/max(.30*dur,step))));
        const double stride=p/step;
        for(int j=0;j<count;j++){
            const double phase=double(j)/count;
            ++nf;
            // Screen with only the sufficient statistics of a common-depth fold.
            double w=0.,b=0.;int observed=0;
            for(int k=0;;k++){
                const int i=int((k+phase)*stride+.5);
                if(i>=n)break;
                const Point& a=x[i];observed+=a.w>0.;
                w+=a.w*a.w;b+=a.w*a.z;
            }
            if(observed<3)continue;
            ++ne;
            if(b*b<3.72*3.72*w)continue;
            // Refine the epoch and the total accumulated period drift locally.
            // Retain at most one trial per sign per coarse cell.
            Fit top[2]={};
            for(int dp=-2;dp<=2;dp++)for(int dt=-2;dt<=2;dt++){
                const double period=p+dp*.097*dur*p/span;
                if(period<low||period>high)continue;
                const double shift=phase*p+dt*.078*dur-dp*.0485*dur;
                Stats a;
                for(int k=-1;;k++){
                    double off=(shift+k*period)/step;
                    if(off<-.5)continue;
                    const int i=int(off+.5);
                    if(i>=n)break;
                    a.add(x[i],k+1);
                }
                if(a.n<3||a.b*a.b<16.*a.w)continue;
                const int sg=a.b>0.?1:-1;
                const Extreme& best=sg==1?a.pos:a.neg;
                double weak=-(sg==1?a.neg:a.pos).z;
                const double err=1./std::sqrt(a.w);
                const double z=abs(a.b)*err;
                const double drop=(abs(a.b)-best.b)/std::sqrt(a.w-best.w);
                const double chi=std::sqrt(max(0.,(a.sq-z*z)/(a.n-1)));
                double odd=0.;
                if(a.odd_w>.01*a.w&&a.odd_w<.99*a.w){
                    odd=sg*(a.odd_b-a.b*a.odd_w/a.w)/std::sqrt(a.odd_w*(1.-a.odd_w/a.w));
                    if(a.first%2)odd=-odd;
                }
                const double score=.61*z+.39*drop-.9*max(0.,chi-1.32)
                                   -.55*max(0.,abs(odd)-2.1)-.55*max(0.,-weak-1.15);
                if(score<3.30||top[sg<0].rating>=score)continue;
                top[sg<0]={score,period,start+shift+(a.first-1)*period,dur,double(sg),z,
                           double(a.n),drop,chi,odd,best.z,weak,abs(a.b)/a.w,err,
                           double(a.last-a.first),double(sg>0?a.good:a.bad)};
            }
            for(int s=0;s<2;s++)if(top[s].rating>0.)fits[s].push_back(top[s]);
        }
    }
    for(int s=0;s<2;s++){
        std::sort(fits[s].begin(),fits[s].end(),order);
        Fit* dest=out+s*keep;
        int used=0;
        for(const auto& f:fits[s]){
            bool dup=false;
            for(int i=0;i<used;i++){
                const Fit& old=dest[i];
                if(abs(f.period-old.period)*max(f.cycles,old.cycles)<.85*dur&&
                   abs(std::remainder(f.epoch-old.epoch,old.period))<.57*dur&&
                   abs(std::remainder(f.epoch+f.cycles*f.period-old.epoch,old.period))<.57*dur){
                    dup=true;break;
                }
            }
            if(!dup)dest[used++]=f;
            if(used==keep)break;
        }
    }
    counters[0]=np;counters[1]=nf;counters[2]=ne;
    return 1;
}
