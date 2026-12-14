// Fold matched-filter profiles from two disjoint campaigns and identify
// consistent pairs of transit phases across their integer cycle separation.
// Inputs contain two columns (locally standardized signed z, inverse error).
// Scores rank discovery clocks only. No information about a held-out visit.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>
namespace {
using std::abs;
using std::max;
using std::min;
using std::vector;

struct Point { double z,w; };
struct Grid { const Point* ptr; int n; double midpoint; };
struct Cell {
    double b=0., wt=0., z=0.;
    int n=0;
};
struct Peak {double time; const Cell* cell;};
struct Summary {
    double b=0.,wt=0.,sq=0.,maxz=-1e10,weak=1e10,maxb=0.,maxwt=0.;
    double oddb=0.,oddwt=0.;
    int n=0,strong=0;
    void add(const Point& p,int sign,int k){
        if(!(p.w>0.))return;
        const double u=sign*p.z,w2=p.w*p.w;
        b+=p.w*u;wt+=w2;sq+=u*u;n++;
        if(u>maxz){maxz=u;maxb=p.w*u;maxwt=w2;}
        if(u<weak)weak=u;
        if((k%2)!=0){oddb+=p.w*u;oddwt+=w2;}
        strong+=u>1.5;
    }
};
struct Match {
    double score,P,epoch,D,sign,mes,z1,z2,n,n1,n2,drop,chi,odd,maxz,minz,depth,error,separation,strong;
};
static_assert(sizeof(Match)==20*sizeof(double),"Unexpected packing");

inline void fold(const Grid& g, double p,double step,int stride,int n,vector<Cell>& cells){
    cells.assign(n,Cell{});
    const double mid=(g.n-1)*.5;
    const int ncycle=int(std::ceil(mid*step/p+.5));
    const double ps=p/step;
    for (int k=-ncycle;k<=ncycle;++k){
        const int start=int(std::llround(mid+k*ps-.5*(n-1)*stride));
        int j=max(0,(-start+stride-1)/stride), i=start+stride*j;
        for(;j<n&&i<g.n;++j,i+=stride){
            const Point& a=g.ptr[i];
            if(a.w>0.){
                Cell& cell=cells[j];
                cell.b+=a.z*a.w;
                cell.wt+=a.w*a.w;
                cell.n++;
            }
        }
    }
    for(auto& v:cells)v.z=v.wt>0. ? v.b/std::sqrt(v.wt):0.;
}
inline void extract(const vector<Cell>& cells,double stride,double threshold,
                    vector<Peak> (&peaks)[2]){
    const int n=int(cells.size());
    peaks[0].clear();peaks[1].clear();
    for(int j=0;j<n;j++){
        const double z=cells[j].z;
        if(abs(z)<threshold)continue;
        const int sg=z>0?1:-1;
        if(abs(z)<=sg*cells[j>0?j-1:n-1].z||abs(z)<sg*cells[j+1==n?0:j+1].z)continue;
        peaks[z<0].push_back({(j-.5*(n-1))*stride,&cells[j]});
    }
}
inline void evaluate(const Grid& g,double t,double p,double step,int sign,
                     int initial,Summary& out){
    const double a=(t-g.midpoint)/step+.5*(g.n-1);
    const double d=p/step;
    const int k0=int(std::ceil((-.5-a)/d)), k1=int(std::floor((g.n-.5-a)/d));
    for(int k=k0;k<=k1;++k){
        const int i=int(std::floor(a+d*k+.5));
        if(i>=0&&i<g.n)out.add(g.ptr[i],sign,k+initial);
    }
}
inline Match assess(const Grid& a,const Grid& b,double epoch,double p,double dur,
                    int sign,int cycles,double step){
    Summary u,v;
    evaluate(a,epoch,p,step,sign,0,u);
    evaluate(b,epoch+cycles*p,p,step,sign,cycles,v);
    if(!u.n||!v.n||u.b<=0||v.b<=0)return {};
    const int n=u.n+v.n;
    const double z1=u.b/std::sqrt(u.wt),z2=v.b/std::sqrt(v.wt);
    if(min(z1,z2)<1.42)return {};
    const double w=u.wt+v.wt,q=u.b+v.b,err=1/std::sqrt(w),z=q*err;
    const Summary& top=(u.maxz>=v.maxz)?u:v;
    if(!(w>top.maxwt)||z<4.15)return {};
    const double drop=(q-top.maxb)/std::sqrt(w-top.maxwt);
    const double chi=std::sqrt(max(0.,(u.sq+v.sq-z*z)/(n-1)));
    const double ow=u.oddwt+v.oddwt;
    double odd=0.;
    if(ow>.015*w&&ow<.985*w)
        odd=(u.oddb+v.oddb-q*ow/w)/std::sqrt(ow*(1-ow/w));
    const double weak=min(u.weak,v.weak);
    const double score=.67*z+.33*drop-.95*max(0.,chi-1.36)
                       -.6*max(0.,abs(odd)-2.1)-.6*max(0.,-weak-1.3);
    return {score,p,epoch,dur,double(sign),z,z1,z2,double(n),double(u.n),double(v.n),
            drop,chi,odd,top.maxz,weak,q/w,err,double(cycles),double(u.strong+v.strong)};
}
bool larger(const Match& a,const Match& b){
    if(a.score!=b.score)return a.score>b.score;
    if(a.P!=b.P)return a.P<b.P;
    return a.epoch<b.epoch;
}
}

extern "C" int fold_pairs(const Point* x,int nx,double midx,
                          const Point* y,int ny,double midy,
                          double dt,double dur,double lo,double hi,int top,Match* out,
                          double* counters){
    if(nx<=2||ny<=2||midx>=midy||dt<=0||dur<dt||lo<=dur||lo>=hi||top<1)return -1;
    Grid a{x,nx,midx},b{y,ny,midy};
    const int stride=max(1,int(std::floor(dur/(4.4*dt))));
    const double delta=stride*dt;
    const double gap=midy-midx;
    const double half=.5*dt*max(nx,ny);
    vector<Cell> ca,cb;
    vector<Peak> pa[2],pb[2];
    vector<Match> entries[4];
    double tiles=0,pairs=0,tested=0;
    for(double left=lo;left<hi;){
        // The worst single-campaign phase drift is roughly 0.18 duration.
        const double right=min(hi,left+left*.36*dur/(half+.5*left));
        const double p=.5*(left+right);
        const double halfwidth=.5*(right-left);
        const int n=max(3,int(std::lround(p/delta)));
        fold(a,p,dt,stride,n,ca);fold(b,p,dt,stride,n,cb);
        extract(ca,delta,1.10,pa);extract(cb,delta,1.10,pb);tiles++;
        for(int s=0;s<2;++s){
            const int sign=s?-1:1;
            if(pa[s].empty()||pb[s].empty())continue;
            const int nominal=int(std::lround(gap/p));
            for(int count=max(1,nominal-1);count<=nominal+1;count++){
                const double shift=count*p-gap;
                const double radius=count*halfwidth+.8*delta;
                if(abs(shift)>p+radius+delta)continue;
                size_t begin=0;
                for(const Peak& first:pa[s]){
                    const double center=first.time+shift;
                    while(begin<pb[s].size()&&pb[s][begin].time<center-radius)begin++;
                    if(begin==pb[s].size())break;
                    for(size_t j=begin;j<pb[s].size()&&pb[s][j].time<=center+radius;j++){
                        const Peak& second=pb[s][j];
                        const Cell& u=*first.cell;const Cell& v=*second.cell;pairs++;
                        if(u.n+v.n<2)continue;
                        const double B=u.b+v.b;
                        if(B*B<4.06*4.06*(u.wt+v.wt))continue;
                        const double P=(gap+second.time-first.time)/count;
                        if(P<lo-delta/count||P>hi+delta/count)continue;
                        const double zero=midx+first.time;
                        tested++;
                        Match best{};
                        // Explore an independent sub-grid offset per campaign.
                        for(double du:{-.52*delta,0.,.52*delta}){
                            for(double dv:{-.52*delta,0.,.52*delta}){
                                const double q=P+(dv-du)/count;
                                if(q<lo||q>hi)continue;
                                auto hit=assess(a,b,zero+du,q,dur,sign,count,dt);
                                if(larger(hit,best))best=hit;
                            }
                        }
                        if(best.score>3.65){
                            vector<Match>& list=entries[2*s+(best.n==2.)];
                            list.push_back(best);
                            if(list.size()>=size_t(top*180)){
                                std::partial_sort(list.begin(),list.begin()+top*50,list.end(),larger);
                                list.resize(top*50);
                            }
                        }
                    }
                }
            }
        }
        left=right;
    }
    for(int group=0;group<4;group++){
        auto& list=entries[group];
        std::sort(list.begin(),list.end(),larger);
        int used=0;
        Match* dest=out+top*group;
        for(const auto& item:list){
            bool duplicate=false;
            for(int j=0;j<used;j++){
                const auto& old=dest[j];
                if(abs(item.P-old.P)<.16*dur&&
                   abs(std::remainder(item.epoch-old.epoch,old.P))<.52*dur&&
                   abs(std::remainder(item.epoch+item.separation*item.P-old.epoch,old.P))<.52*dur){
                    duplicate=true;break;
                }
            }
            if(!duplicate)dest[used++]=item;
            if(used>=top)break;
        }
    }
    counters[0]=tiles;counters[1]=pairs;counters[2]=tested;
    return 1;
}

// Unconstrained local line plus weakly regularized quadratic curvature.
// The wider baseline preserves more information from low S/N transits.
// A global width and a local variance guard are applied in the caller.
namespace {
inline double fleck(double v){
    constexpr double r=.13;
    if(v<=-.5)return 0.;
    if(v<r-.5)return .5*(v+.5)*(v+.5)/r;
    if(v<.5-r)return .5+v-.5*r;
    if(v<.5)return 1.-r-.5*(.5-v)*(.5-v)/r;
    return 1.-r;
}
}
extern "C" int broad_profile(const double* t,const double* y,int n,double sigma,
                              double ref,int size,double dt,double duration,double cadence,
                              double* out){
    if(!(n>100&&duration>0.&&sigma>0.&&dt>0.))return -1;
    const double exp=cadence/duration;
    const double l=std::max(3.75,.205/duration);
    int first=0,last=0;
    for(int i=0;i<size;i++){
        const double center=ref+i*dt;
        while(first<n&&t[first]<center-duration*l)first++;
        while(last<n&&t[last]<center+duration*l)last++;
        if(last-first<12)continue;
        double xx=0.,x2x=0.,x2x2=0.,f=0.,xf=0.,x2f=0.,ff=0.;
        double h=0.,xh=0.,x2h=0.,hh=0.,fh=0.,sx=0.;
        int nl=0,nr=0,inside=0;
        for(int j=first;j<last;j++){
            const double v=(t[j]-center)/duration;
            const double a=std::abs(v)>.5*(1.+exp)?0.:(fleck(v+exp*.5)-fleck(v-exp*.5))/exp;
            const double x=v/l,z=x*x;
            double val=y[j];
            nl+=(v<-.65);nr+=(v>.65);inside+=(a>.16);
            sx+=x;xx+=z;x2x+=z*x;x2x2+=z*z;
            f+=val;xf+=x*val;x2f+=z*val;ff+=val*val;
            h+=a;xh+=x*a;x2h+=z*a;hh+=a*a;fh+=val*a;
        }
        const double nobs=last-first;
        if(nl<4||nr<4||inside<2||h*exp<.34)continue;
        // Center and project out the slope before fitting any curvature.
        const double var=xx-sx*sx/nobs;
        if(var<1.e-8)continue;
        const double bf=xf-sx*f/nobs,bh=xh-sx*h/nobs,bq=x2x-sx*xx/nobs;
        const double qf=x2f-xx*f/nobs-bq*bf/var,qh=x2h-xx*h/nobs-bq*bh/var;
        const double qq=x2x2-xx*xx/nobs-bq*bq/var+.045*nobs;
        const double info=hh-h*h/nobs-bh*bh/var-qh*qh/qq;
        if(info<.12)continue;
        const double numer=-(fh-f*h/nobs-bf*bh/var-qf*qh/qq);
        const double scatter=ff-f*f/nobs-bf*bf/var-qf*qf/qq-numer*numer/info;
        double* dst=out+4*i;
        dst[0]=numer/info;
        dst[1]=std::sqrt(info)/sigma;
        dst[2]=std::min(1.,h*exp/.87);
        dst[3]=std::sqrt(std::max(0.,scatter/(nobs-4.)))/sigma;
    }
    return 1;
}
