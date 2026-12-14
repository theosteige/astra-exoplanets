// Fast equivalent of refine.windows(), followed by a trapezoid at zero shift.
// ravelled times and flux are contiguous per sector. No calculations on unseen data.
#include <cmath>
#include <algorithm>
#include <vector>
static double median(std::vector<double>& d){
  if (d.empty())return 0.;
  auto mid=d.begin()+d.size()/2;
  std::nth_element(d.begin(),mid,d.end());
  if (d.size()%2)return *mid;
  return .5*(*mid+*std::max_element(d.begin(),mid));
}
static inline double area(double t,double h,double g){
  if(t<0)return -area(-t,h,g);
  if(t>=h)return h-g*.5;
  if(t<=h-g)return t;
  double u=h-t;return h-g*.5-.5*u*u/g;
}
extern "C" void phgrid(const double* t,const double* y,int ns,const int* stop,const double* pars,int nphase,const double* ep,double p,double d,double ing,double sign,double* out){
  std::vector<double> x,outside;
  for(int q=0;q<nphase;q++){
    double sum=0.,weight=0.;int nev=0,ini=0;
    double h=d*.5,g=d*ing;
    for(int j=0;j<ns;j++){
      int a=ini,b=stop[j];ini=b;
      if(b-a<9)continue;
      int lo=int(std::ceil((t[a]-ep[q])/p)),hi=int(std::floor((t[b-1]-ep[q])/p));
      double e=pars[2*j]*12.,sig=pars[2*j+1];
      for(int k=lo;k<=hi;k++){
        double center=ep[q]+k*p;
        int l=std::lower_bound(t+a,t+b,center-d*3.45/24.)-t;
        int r=std::lower_bound(t+l,t+b,center+d*3.45/24.)-t;
        int n=r-l;
        if(n<9)continue;
        x.resize(n);
        double mx=0.,my=0.;int nl=0,nr=0,ncen=0;
        for(int u=0;u<n;u++){
          double xx=(t[l+u]-center)*24.;
          nl+=int(xx<-.6*d);nr+=int(xx>.6*d);ncen+=int(std::abs(xx)<.75*d);
          x[u]=xx;mx+=xx;my+=y[l+u];
        }
        if(nl<2||nr<2||ncen<.45*d/24./pars[2*j])continue;
        mx/=n;my/=n;
        double sxx=0.,sxy=0.;
        for(int u=0;u<n;u++){
          double dx=x[u]-mx;
          sxx+=dx*dx;sxy+=dx*y[l+u];
        }
        double slope=sxy/sxx;
        outside.clear();
        double kt=0.,kt2=0.,ky=0.,kx=0.;
        for(int u=0;u<n;u++){
          double res=y[l+u]-my-slope*(x[u]-mx);
          if(std::abs(x[u])>.85*d)outside.push_back(res);
          if(std::abs(x[u])>=h+e)continue;
          double r=(area(x[u]+e,h,g)-area(x[u]-e,h,g))/(2*e);
          kt+=r;kt2+=r*r;ky+=r*res;kx+=r*(x[u]-mx);
        }
        double med=median(outside);
        for(double&z:outside)z=std::abs(z-med);
        double sc=std::max(sig,.8*1.4826022*median(outside));
        double ivar=1/(sc*sc),w=(kt2-kt*kt/n-kx*kx/sxx)*ivar;
        if(w>0){sum+=ky*ivar*sign;weight+=w;}
        nev++;
      }
    }
    out[3*q]=sum;out[3*q+1]=weight;out[3*q+2]=nev;
  }
}
