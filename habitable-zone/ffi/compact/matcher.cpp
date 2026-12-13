// Two local single-event seeds define an integer family of periods. For each
// pair evaluate ALL covered epochs at each period, keeping the best recurrence.
// Both signs pass through identical code. Scores solely rank exploratory trials.
#include <cmath>
#include <algorithm>
#include <cstdint>
struct Cell {float z,w,sec;};
extern "C" int score(const Cell* bins, int n, const int* ix, int m, double pmin, double pmax, double sign, double *out){
 int rec=0;
 for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
   int u=ix[a], v=ix[b];
   int first=std::max(1,int(std::ceil((v-u)/pmax))),last=int((v-u)/pmin);
   double best=0;
   for(int k=first;k<=last;k++){
     double p=double(v-u)/k;
     int j0=-(int)((u+.49)/p), jlast=(int)((n-.51-u)/p);
     double wy=0, wt=0, sq=0, maxz=-1000, minz=1000, wo=0, yo=0;
     int cnt=0, above=0, strong=0, ns=0, ls=0;
     for(int j=j0;j<=jlast;j++){
       int h=int(u+j*p+.5); if (h<0||h>=n||bins[h].w<=0)continue;
       double z=bins[h].z*sign,w=bins[h].w;
       int s=(int)bins[h].sec;
       // Cap isolated defects, keeping a separate maximum and minimum.
       z=std::clamp(z,-9.,9.);
       if(z>2.2){above++;if(ls!=s){ls=s;ns++;}}
       if(z>3.)strong++;
       if(z>maxz){maxz=z;wo=w*w;yo=w*z;}
       minz=std::min(minz,z);
       wy+=w*z;wt+=w*w;sq+=z*z;
       cnt++;
     }
     if(cnt<3||above<2||ns<2||wt<=0||wy<0)continue;
     double z=wy/std::sqrt(wt);
     double drop=(wy-yo)/std::sqrt(std::max(wt-wo,1.e-12));
     double chi=std::max(0.,sq-z*z)/(cnt-1);
     double rank=.48*z+.52*drop-1.1*std::max(0.,std::sqrt(chi)-1.2)-.38*std::max(0.,-minz-2.5);
     if(rank<=best)continue;
     best=rank;
     double *o=out+rec*14;
     o[0]=u;o[1]=v;o[2]=k;o[3]=p;o[4]=z;o[5]=drop;o[6]=rank;o[7]=wy/wt;
     o[8]=chi;o[9]=cnt;o[10]=above;o[11]=ns;o[12]=maxz;o[13]=minz;
   }
   if(best>0)rec++;
 }
 return rec;
}
