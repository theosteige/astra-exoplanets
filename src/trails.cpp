// Exact residual matched-filter normalization for discretely shifted stellar templates.
// The velocity grid is uniform, so varying the systemic offset walks along
// diagonals of each Gram matrix. No FFT or diagonal approximation to the norm.
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
extern "C" int trails(int n,int ng,int iters,const double* w,const double* c,const double* d,
                     const double* sines,double* out){
    if(ng!=363 || n>150 || n<2)return -1;
    const int zero=181, m=121;
    double tw=0.;
    for(int i=0;i<n;i++) tw+=w[i];
    std::vector<int> v(n);
    std::vector<double> u(n);
    for(int it=0;it<iters;it++){
        double best=-1e30,minz=1e30,bk=0,bg=0,bsig=0;
        for(int k=-120;k<=120;k+=2) {
            if(std::abs(k)<4)continue;
            double den[m]={},num[m]={};
            for(int i=0;i<n;i++){
                double q=zero-60.-sines[it*n+i]*k;
                int a=int(q);v[i]=a;u[i]=q-a;
                if(a<0 || a+m>=ng)return -2;
                const double x=w[i]*(1.-u[i]),y=w[i]*u[i];
                auto z=c+i*ng+a;
                for(int l=0;l<m;l++)num[l]+=x*z[l]+y*z[l+1];
            }
            // Compute sum_i w_i ||T_i||^2 - ||sum_i w_i T_i||^2 / sum_i w_i.
            for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
                int a=v[i], b=v[j];
                double f=i==j?w[i]*(1.-w[i]/tw):-2.*w[i]*w[j]/tw;
                auto D=d+(b-a+ng-1)*ng+a;
                const double A=f*(1.-u[i])*(1.-u[j]),B=f*(1.-u[i])*u[j];
                const double C=f*u[i]*(1.-u[j]),P=f*u[i]*u[j];
                for(int l=0;l<m;l++)
                    den[l]+=A*D[l]+B*D[l+ng]+C*D[l-ng+1]+P*D[l+1];
            }
            for(int l=0;l<m;l++){
                if(den[l]<=0.)return -3;
                double z=num[l]/std::sqrt(den[l]);
                if(z>best){best=z;bk=k;bg=l-60;bsig=1./std::sqrt(den[l]);}
                if(z<minz)minz=z;
            }
        }
        double *r=out+it*5;
        r[0]=best;r[1]=bk;r[2]=bg;r[3]=bsig;r[4]=minz;
    }
    return 0;
}
