// Bake tileable material maps. Work in radians so that currents continue across the meridian.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <thread>
#include <string>
using namespace std;
using d=double;
const d pi=3.141592653589793,tau=2*pi;
struct RGB{
 d r,g,b;
 RGB operator+(RGB c)const{return {r+c.r,g+c.g,b+c.b};}
 RGB operator*(RGB c)const{return {r*c.r,g*c.g,b*c.b};}
 RGB operator*(d k)const{return {r*k,g*k,b*k};}
};
d sq(d a){return a*a;}
d sat(d a){return clamp(a,0.,1.);}
d sm(d a){return a*a*(3.-2.*a);}
d S(d a,d b,d v){return sm(sat((v-a)/(b-a)));}
template<class T> T mix(T a,T b,d t){return a*(1.-t)+b*t;}
uint32_t H(uint32_t u){u=(u^(u>>16))*0x7feb352dU;u=(u^(u>>15))*0x846ca68bU;return u^(u>>16);}
d h(int x,int y,int z=0){return H(x*3644798167u+y*1832124787u+z*174317297u+42813019u)/2147483648.-1;}
d n(d x,d y,int z=0){
 int i=floor(x),j=floor(y);d fx=sm(x-i),fy=sm(y-j);
 return mix(mix(h(i,j,z),h(i+1,j,z),fx),mix(h(i,j+1,z),h(i+1,j+1,z),fx),fy);
}
d noise3(d x,d y,d z){int k=floor(z);return mix(n(x,y,k),n(x,y,k+1),sm(z-k));}
d fb(d x,d y,int oct=6,d f=.54){
 d sum=0,a=1;
 for(int i=0;i<oct;++i){
  sum+=a*n(x,y);
  d t=x;x=1.56*x-1.305*y+19.19;y=1.305*t+1.56*y-9.2;a*=f;
 }
 return sum;
}
d vol(d x,d y,d z,int oct=6,d f=.54){
 d a=1,sum=0;for(int i=0;i<oct;i++){
  sum+=a*noise3(x,y,z);
  d t=x;x=.72*t+1.874*y+16.3;y=1.874*t-.72*y-11.13;z=z*2.03+9.23;a*=f;
 }return sum;
}
d phase(d x){return x-tau*floor(x/tau+.5);}
void vortex(d& x,d& y,d cx,d cy,d radius,d elongation,d turns){
 d u=phase(x-cx)/elongation,v=y-cy;
 d r=(u*u+v*v)/(radius*radius);
 if(r>9.)return;
 d a=turns*exp(-r*.78)/(1.+1.7*r);
 d co=cos(a)-1.,si=sin(a);
 x+=(co*u-si*v)*elongation;y+=si*u+co*v;
}
RGB palette(d t){
 static RGB p[]={
 {5,20,45},{9,38,76},{16,69,105},{28,103,133},{49,143,162},{95,178,184},
 {158,208,209},{214,225,215},{244,228,199},{255,245,225}};
 t=clamp(t,0.,.999999)*9;
 int k=t;return mix(p[k],p[k+1],t-k);
}
RGB clouds(d x,d y){
 d daily=fb(20*x,29*y,6);
 d adv=.012*fb(x*11,y*44,5)+.0027*daily;
 d v=y+adv+.00077*fb(139*x,77*y,5),u=x+.009*fb(16*x,26*y+50,5);
 d eye=1e6,ev=0,ey=0;
 // A large anticyclone and several trains of smaller eddies.
 for(int j=0;j<7;j++){
  d a=(j==0?.22:phase(.24+4.131*j)),b=j==0?.154:.66*h(j,4);
  d R=j==0?.156:.045+.08*(.5+.5*h(j,8)),q=j==0?1.63:1.28+.26*h(j,93);
  d t=sq(phase(u-a)/(R*q))+sq((v-b)/R);
  if(t<eye){eye=t;ev=.5+.5*h(33,j);ey=j==0?1:0;}
  vortex(u,v,a,b,R,q,(j%2?-1.:1.)*(j?9.5:13.3));
 }
 for(int k=0;k<4;k++){
  d cell=.34/(1+.97*k);
  int l=floor(u/cell);
  for(int i=l-1;i<=l+1;i++){
   d a=cell*(i+.5+.24*h(i,k)),b=.84*h(15*i+12,k+53);
   vortex(u,v,a,b,cell*(.207+.107*h(i,k+43)),1.4,h(i,76+k)*15.1);
  }
 }
 d sw=fb(u*3.5+32,v*7.3,4),eddy=fb(u*7.+6,v*16.,5);
 d lat=v+.030*sw+.010*eddy;
 d speed=.11*sin(lat*13+.5)+.033*sin(36*lat+2.)+.02*eddy;
 u+=speed;v=lat;
 for(int i=0;i<5;i++){
  d k=pow(2.38,i),s=.013/k;
  d a=fb(u*7*k+14*i,v*12*k-41.3,3),b=fb(u*12*k,v*16*k+19*i,3);
  u+=s*2.4*a;v+=s*b;
 }
 d flow=fb(u*3.6,v*17.1,6),stri=fb(u*19.+flow,v*94.+.7*flow,6,.59);
 d f=fb(u*68.+3*stri,v*265.-2*flow,4,.57);
 d t=.48+.122*sin(v*12.1-.32)+.142*cos(v*21.3+1.43)+.12*sin(v*41+.8)+.064*cos(v*73+flow)
   +.071*sin(v*109-1.2*flow)+.043*sin(v*302+.9*stri)+.025*sin(590*v+3*stri)+.143*flow+.095*stri+.034*f+.018*daily;
 d rr=sqrt(eye);
 if(rr<1.48){
  d wave=.51+.095*cos(rr*8-1.)+.06*sin(rr*31+flow)+.021*sin(rr*97+stri)+.092*stri+.06*flow;
  wave+=.12*ey+.08*ev;
  t=mix(t,wave,.61*S(1.44,.48,rr));
  t=mix(t,.07+.21*ev+.08*stri,S(.194,.08,rr));
 }
 RGB c=palette(t);
 d warmth=S(-.5,.77,fb(u*3-1,v*10.3,5)+.3*stri)*S(.45,.83,t+.14*flow);
 c=mix(c,RGB{236,155,102}*(.8+.17*t+.075*f),warmth*.52);
 RGB top={222,235,230};d shadow=fb(x*9+.2*flow,y*40+8.1,5,.6);
 d ice=S(.16,1.53,shadow+.25*f+.14*daily);
 c=mix(c,top*(.96+.07*daily),.26*ice);
 return c*(1+.052*fb(153*x,355*y,4,.61)+.016*fb(750*x,903*y,3));
}
d cellBorder(d x,d y){
 int i=floor(x),j=floor(y);d a=1e6,b=a;
 for(int v=j-1;v<=j+1;v++)for(int u=i-1;u<=i+1;u++){
  d ds=sq(u+.5+.46*h(u,v)-x)+sq(v+.5+.46*h(u,v,12)-y);
  if(ds<a){b=a;a=ds;}else if(ds<b)b=ds;
 }
 return sqrt(b)-sqrt(a);
}
RGB plasma(d x,d y){
 d t=fb(x*8,y*8,4),v=fb(x*32+t*.77,y*32,5,.57);
 d a=x+.006*v,b=y+.008*fb(x*41,y*36+.14*t,4);
 d f=fb(a*84+v,b*84,4,.59);
 d c=cellBorder(a*115+.12*f,b*115);
 d g=fb(x*271,y*291,4,.6),m=fb(a*11,b*14,5);
 d fil=abs(sin(fb(x*6+.17*m,y*8,7)*6.1+.3*v));
 d r=.55+.106*t+.15*v+.14*f+.176*g+.25*S(.023,.42,c);
 d field=.37+.24*m+.18*v+.08*g+.05*t+.12*f;
 d spots=S(1.32,2.25,m-.28*v+.16*f+.1*g);
 d loops=S(.34,1.,m*.7+.38*t+.1*f)*pow(1-fil,3);
 return RGB{r,field,loops+.06+spots*.7}*255.;
}
RGB space(d x,d y){
 // Oblique, depth-integrated illuminated dust and filaments.
 d u=x*1.5,v=y*2.9+.29*sin(x*4.03+.76)+.46*cos(x*1.85+1.34);
 d a=fb(u*2.4-4.1,v*3.25,5),b=fb(u*3.9+5*v*.21,v*4+4,5);
 u+=b*.108;v+=a*.19+.05*b;
 d dark=fb(u*5+1,v*7+3,6,.6),A=0;
 RGB color={0,0,0};
 for(int k=0;k<20;k++){
  d z=1.2-k*.123;
  d r=v-.55*z+.09*u+.17*sin(z*3.2-u*5.14);
  d f=vol(u*3.5-1,r*4.9,z*2.8,6,.59);
  d g=vol(u*11.+.5*f,r*15.+f,z*7,4,.61);
  d density=sat(.47+.48*f+.19*g-.5*abs(r)-.17*abs(z)+.06*b);
  density*=density;
  d absorption=sat(.092*density+.22*density*S(.04,-.64,dark+.15*f-.23*z));
  d lights=exp(-1.23*r*r-.43*z*z)*(.42+.36*a+.14*b+.15*g);
  d d1=sq(u-.5)+sq(r+.33)+sq(z-.2),d2=sq(u+1.17)+sq(r-.02)+sq(z+.12);
  d core=exp(-2.7*d1)+.8*exp(-4*d2);
  d light=sat(lights+core*.98);
  RGB col=mix(RGB{34,81,140},RGB{91,191,243},S(0,1.,light+.32*g));
  d w=sat(.31+.38*fb(x*4.,y*6+8,3)+.76*(core+.15*f));
  col=mix(col,RGB{251,133,73}*(.7+.38*light),w*w);
  col=mix(col,RGB{255,232,191},sat(core*.86+.39*g+.18*light-.17));
  color=color*(1.-absorption)+col*(.32*light*density*(.42+.47*abs(g)));
  A+=absorption;
 }
 d trail=fb(u*19+1.15*b,v*28+dark,8,.68);
 d fine=fb(u*79+.21*trail,v*119,5,.64);
 d valley=exp(-.72*sq(v-.061*u));
 d vein=S(.12,.9,dark+.28*trail+.26*fine);
 d mask=S(.015,.51,abs(fb(u*6.,v*9.,8,.63)+.12*trail));
 color=color*(.85+.30*trail+.15*fine)*(.38+.62*vein)*(.52+.48*mask)+RGB{5,12,21}*(valley*(1+.17*fine));
 return color*(1.67*S(1.57,1.27,abs(y)));
}
// A periodic three-channel 128^3 density field laid out as 16 x 8 slices.
d tiled(d x,d y,d z,int size){
 x=x*size;y=y*size;z=z*size;
 int i=floor(x),j=floor(y),k=floor(z);
 d a=sm(x-i),b=sm(y-j),c=sm(z-k);
 auto H=[&](int dx,int dy,int dz){return h((i+dx)%size,(j+dy)%size,(k+dz)%size);};
 auto L=[&](int t){return mix(mix(H(0,0,t),H(1,0,t),a),mix(H(0,1,t),H(1,1,t),a),b);};
 return mix(L(0),L(1),c);
}
d worley(d x,d y,d z,int size){
 x*=size;y*=size;z*=size;
 int i=floor(x),j=floor(y),k=floor(z);
 d least=10.;
 for(int dz=-1;dz<=1;dz++)for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++){
  int u=(i+size+dx)%size,v=(j+size+dy)%size,w=(k+size+dz)%size;
  d a=i+dx+.5+.46*h(u,v,w),b=j+dy+.5+.46*h(u,v,w+588),c=k+dz+.5+.46*h(u,v,w+72);
  least=min(least,sq(x-a)+sq(y-b)+sq(z-c));
 }
 return 1.-sat(sqrt(least));
}
RGB volume(d lon,d lat){
 int i=(lon/tau+.5)*2048,j=(lat/pi+.5)*1024;
 d x=((i%128)+.5)/128,y=((j%128)+.5)/128,z=((i/128)+16*(j/128)+.5)/128;
 d base=tiled(x,y,z,5);
 d fract=base+.56*tiled(x,y,z,10)+.31*tiled(x,y,z,20)+.17*tiled(x,y,z,40)+.09*tiled(x,y,z,80);
 d cell=.63*worley(x,y,z,9)+.24*worley(x,y,z,18)+.13*worley(x,y,z,39);
 return RGB{.5+.37*fract,cell,.5+.5*tiled(x+.297,y+.395,z+.173,4)}*255.;
}
int main(int argc,char**argv){
 if(argc<3)return 1;
 string mode=argv[1];int w=atoi(argv[2]),height=w/2;
 auto make=mode=="volume"?volume:mode=="sky"?space:mode=="plasma"?plasma:clouds;
 vector<unsigned char> pixels(w*height*3);
 atomic<int> row(0);
 auto work=[&](){
  for(;;){
   int j=row.fetch_add(1);if(j>=height)break;
   d y=(d(j+.5)/height-.5)*pi;
   for(int i=0;i<w;i++){
    d x=((i+.5)/w-.5)*tau;RGB c=make(x,y);
    if(mode!="volume"&&abs(x)>2.82){d a=.5*S(2.82,pi,abs(x));c=mix(c,make(x-copysign(tau,x),y),a);}
    int k=3*(j*w+i);
    for(d value:{c.r,c.g,c.b})pixels[k++]=clamp(value+.5,0.,255.);
   }
  }
 };
 vector<thread> threads;for(int i=0;i<6;i++)threads.emplace_back(work);
 for(auto&t:threads)t.join();
 printf("P6\n%d %d\n255\n",w,height);
 fwrite(pixels.data(),1,pixels.size(),stdout);
}
