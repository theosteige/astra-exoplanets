// Cross-fitted robust local polynomial model of logarithmic flux vs pointing and time.
// One target and one campaign in memory per call. All loops are serial.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
constexpr int M=8;
struct Row{double x[M], y, w0, w, res;};
double median(std::vector<double>& x){
    const int n=x.size();
    std::nth_element(x.begin(),x.begin()+n/2,x.end());
    double v=x[n/2];
    if(n%2==0)v=.5*(v+*std::max_element(x.begin(),x.begin()+n/2));
    return v;
}
inline bool fit(const std::vector<Row>& rows,double* b){
    double a[M][M+1]={};
    for(const Row& r:rows){
        for(int i=0;i<M;++i){
            const double w=r.x[i]*r.w;
            for(int j=0;j<=i;++j)a[i][j]+=w*r.x[j];
            a[i][M]+=w*r.y;
        }
    }
    for(int i=0;i<M;++i){
        a[i][i]+=(i==0?1.e-9:(i<4?.001:.01));
        for(int j=0;j<i;++j)a[j][i]=a[i][j];
    }
    for(int k=0;k<M;++k){
        if(!(a[k][k]>1.e-13))return false;
        for(int i=k+1;i<M;++i){
            const double f=a[i][k]/a[k][k];
            for(int j=k+1;j<=M;++j)a[i][j]-=f*a[k][j];
        }
    }
    for(int k=M-1;k>=0;--k){
        double rhs=a[k][M];
        for(int j=k+1;j<M;++j)rhs-=a[k][j]*b[j];
        b[k]=rhs/a[k][k];
    }
    return true;
}
}

extern "C" int surface(const double* x,int n,double dt,double du,double dv,double gap,double* out){
    if(n<40||dt<=0.||du<=0.||dv<=0.||gap<=0.)return -1;
    int l=0,r=0,count=0;
    std::vector<Row> pts;
    std::vector<double> residuals;
    for(int i=0;i<n;++i){
        const double* p=x+5*i;
        while(l<n&&x[5*l]<p[0]-3.*dt)++l;
        while(r<n&&x[5*r]<=p[0]+3.*dt)++r;
        pts.clear();
        double nearest=1000.;
        for(int j=l;j<r;++j){
            const double* v=x+5*j;
            const double tm=v[0]-p[0];
            if(v[4]==0.||std::abs(tm)<=gap)continue;
            const double a=(v[2]-p[2])/du,b=(v[3]-p[3])/dv,c=tm/dt;
            const double dist=a*a+b*b+c*c;
            if(dist>=9.)continue;
            nearest=std::min(nearest,dist);
            const double w=std::exp(-.5*dist);
            pts.push_back({{1.,a,b,c,a*a,a*b,a*c,c*c},v[1],w,w,0.});
        }
        if(pts.size()<12)continue;
        double coef[M]={},sig=1.;
        bool ok=true;
        for(int pass=0;pass<3;++pass){
            if(!fit(pts,coef)){ok=false;break;}
            residuals.clear();
            for(auto& v:pts){
                double yhat=0.;
                for(int k=0;k<M;++k)yhat+=coef[k]*v.x[k];
                v.res=v.y-yhat;
                residuals.push_back(v.res);
            }
            const double med=median(residuals);
            for(double& z:residuals)z=std::abs(z-med);
            sig=std::max(.00008,1.4826*median(residuals));
            if(pass!=2)for(Row& v:pts)v.w=v.w0*std::min(1.,2.5*sig/std::max(1.e-12,std::abs(v.res)));
        }
        if(!ok)continue;
        double w=0.,w2=0.;
        for(auto& v:pts){w+=v.w;w2+=v.w*v.w;}
        const double neff=w*w/w2;
        out[5*i]=std::expm1(p[1]-coef[0])*1.e6;
        out[5*i+1]=neff;
        out[5*i+2]=sig*1.e6;
        out[5*i+3]=std::sqrt(nearest);
        out[5*i+4]=coef[0];
        ++count;
    }
    return count;
}
