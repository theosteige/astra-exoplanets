// "First Light" — original eight-beat swells, a five-note glass motif and filtered wind.
// c++ -O3 -std=c++17 score.cpp -o score && ./score > master.f32
// The master is interleaved stereo f32le, 48 kHz.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
#include <random>
using namespace std;
constexpr int hz=48000,N=hz*120,tableN=1<<16;
constexpr double tau=6.283185307179586;
using wave=vector<float>;
array<wave,2> direct{wave(N),wave(N)},room{wave(N),wave(N)};
mt19937 prng(421712);
double U(){return prng()*(1./4294967296.);}
double sat(double x){return clamp(x,0.,1.);}
double S(double x){x=sat(x);return x*x*(3.-2*x);}
double frequency(int m){return 440.*exp2((m-69)/12.);}
double table[tableN+1];
inline double sine(double cycles){
 double p=(cycles-floor(cycles))*tableN;
 int k=int(p);return table[k]+(table[k+1]-table[k])*(p-k);
}
struct Voice{
 double L,R,tail;
 int start,end;
 Voice(double begin,double duration,double volume,double pan,double mix=.52){
  start=round(hz*begin);end=min(N,start+int(hz*duration));
  L=volume*sqrt(.5-pan*.5);R=volume*sqrt(.5+pan*.5);tail=mix;
 }
 void play(int n,double x){
  if(n<0)return;
  direct[0][n]+=x*L;direct[1][n]+=x*R;
  room[0][n]+=x*L*tail;room[1][n]+=x*R*tail;
 }
};
void bow(int midi,double begin,double duration,double amp,double brightness,double pan,double attack=2.65){
 double f0=frequency(midi),decay=duration*.39;
 for(int j=-2;j<=2;j++){
  Voice v(begin+U()*.3,duration,.254*amp,clamp(pan+.21*j,-.93,.93),.717);
  double f=f0*(1+j*.00165+.00042*(U()-.5)),w1=.109+U()*.09,w2=.34+U()*.14;
  double p=U(),p1=U(),p2=U(),p3=U(),n=0;
  double tone=brightness*(.92+.16*U()),vib=.00081+.0003*U();
  for(int k=v.start;k<v.end;k++){
   double t=(k-v.start)*(1./hz);
   double breath=1+.19*sine(w1*t+p1)+.09*sine(w2*t+p2);
   double env=S(t/attack)*S((duration-t)/decay)*breath;
   p+=f*(1.+vib*sine(w1*t+p3)+.00056*sine(4.7*t+p2))/hz;
   double q=tone*(.94+.17*sine(.25*t+p1));
   double string=sine(p)+q*(.38*sine(2*p+.07)+.24*sine(3*p+.15)+.111*sine(4.*p+.39)+.084*sine(5.*p+.14)+.039*sine(6*p+.82));
   v.play(k,string*env);
  }
 }
}
void key(int m,double at,double velocity,double pan,double sustain=1.){
 double f=frequency(m),d=sustain*(m<61?2.4:1.57);
 Voice v(at,d*4.6,velocity,pan,1.1);
 double a=U();
 for(int k=v.start;k<v.end;k++){
  double t=(k-v.start)/double(hz),p=t*f;
  double note=exp(-t/d)*(sine(p)+.24*sine(p*1.00157+a));
  note+=exp(-t*1.8/d)*(.404*sine(p*2.001)+.24*sine(p*3.002));
  note+=exp(-t*5./d)*(.127*sine(p*4.014)+.082*sine(p*5.024)+.067*sine(p*6.029)+.031*sine(p*8.068));
  double attack=S(t/.018)*(.8+.2*exp(-7.*t));
  v.play(k,note*attack);
 }
}
void echoKey(int m,double t,double v,double pos,double sustain=1.){
 key(m,t,v,pos,sustain);key(m,t+.715,v*.22,-pos*.85,sustain);key(m,t+1.43,v*.091,pos*.42,sustain);
}
void bass(int m,double t,double length,double amp){
 double f=frequency(m);
 Voice v(t,length,amp,0,.14);
 for(int k=v.start;k<v.end;k++){
  double x=(k-v.start)/double(hz),p=f*x;
  v.play(k,S(x/1.15)*S((length-x)/2.46)*(sine(p)+.319*sine(2*p)+.19*sine(3*p)+.07*sine(4*p))*(1+.061*sine(.217*x)));
 }
}
void atmosphere(double t,double duration,double amp,double bright){
 for(int side=0;side<2;side++){
  Voice v(t,duration,amp,side?1:-1,.48);
  double b=0,d=0,bass=0,lows=0,high=0,hiss=0;
  for(int k=v.start;k<v.end;k++){
   double x=(k-v.start)/(duration*hz);
   double g=S(x/.71)*S((1.-x)/.29);
   double n=U()*2.-1;
   b+=.012*(n-b);bass+=.003*(b-bass);
   lows+=.002*(bass-lows);
   d+=(n-d)*(.043+g*.055);high+=.039*(d-high);
   hiss+=.3*(n-hiss);
   v.play(k,g*(1.02*(bass-lows)+bright*(high*.093+(hiss-d)*.025)));
  }
 }
}
void footfall(double t,double volume){
 Voice v(t,2.4,volume,0,.42);
 double p=0;
 for(int k=v.start;k<v.end;k++){
  double x=(k-v.start)/double(hz);p+=(46.25+16.*exp(-x*12.))/hz;
  v.play(k,S(x/.096)*exp(-2.47*x)*(sine(p)+.2*sine(2*p)));
 }
}
// Householder feedback delay network with a high-frequency absorption filter.
void reverberate(){
 const int lengths[8]={2663,3491,4919,5861,6833,7561,8693,9601};
 vector<wave> delays;for(int l:lengths)delays.push_back(wave(l));
 double memory[8]={},g[8]={},lo[8]={};
 for(int j=0;j<8;j++)g[j]=pow(.001,lengths[j]/(hz*6.81));
 for(int k=0;k<N;k++){
  double a[8],s=0;
  for(int j=0;j<8;j++){
   double v=delays[j][k%lengths[j]];
   memory[j]+=.385*(v-memory[j]);lo[j]+=.013*(memory[j]-lo[j]);
   a[j]=memory[j]-lo[j]*.114;s+=a[j];
  }
  direct[0][k]+=.216*(a[0]-a[2]+a[4]-a[6]+a[7]);
  direct[1][k]+=.216*(a[1]-a[3]+a[5]-a[7]-a[4]);
  for(int j=0;j<8;j++){
   double input=room[j%2][k]*((j==1||j==2||j==5||j==6)?-.65:.65);
   delays[j][k%lengths[j]]=input+(a[j]-.25*s)*g[j];
  }
 }
}
int main(){
 for(int i=0;i<=tableN;i++)table[i]=sin(tau*i/tableN);
 const int notes[][6]={
 {26,45,50,57,64,66},{23,42,50,57,62,66},{19,43,50,59,62,69},{21,45,52,59,62,64},
 {23,42,49,57,62,66},{19,43,50,57,62,66},{28,47,55,59,62,66},{21,45,52,57,62,64},
 {26,45,50,57,61,66},{23,47,54,57,62,66},{19,43,50,59,62,69},{21,45,52,59,61,64},
 {19,43,50,57,62,66},{21,45,52,57,62,64},{26,45,50,57,64,66}};
 const double energy[]={.56,.51,.706,.72,.83,.946,.931,.887,1.12,.86,.74,.63,.72,.79,.409};
 const int melody[][6]={
 {69,0,76,0,74,0},{66,0,0,69,0,73},{71,0,69,0,62,0},{64,0,0,69,0,0},
 {66,0,73,0,74,76},{78,0,76,0,74,0},{71,0,69,66,64,0},{69,0,73,0,76,0},
 {78,0,81,0,76,74},{73,0,0,69,0,66},{71,0,69,62,0,0},{64,0,69,0,0,0},
 {71,0,74,0,76,0},{69,0,71,73,76,0},{74,0,0,0,0,0}};
 const double timing[]={.23,1.5,2.85,4.17,5.6,6.95};
 for(int j=0;j<15;j++){
  double time=j*8.,e=energy[j];
  auto chord=notes[j];
  bass(chord[0],time-1,10.,.197*e);
  for(int i=1;i<6;i++){
   double pan=(i%2?1:-1)*(.07*i+.107);
   bow(chord[i],time-2.09+.18*i,11.42+.125*i,.089*e*(i>4?.66:1),.39+.54*e,pan);
  }
  for(int i=0;i<6;i++)if(melody[j][i])echoKey(melody[j][i],time+timing[i],.078*e,.47*sin(.62*j+1.48*i),1.141);
  if(j>=2&&j<=10){
   int arp[]={1,2,3,5,4,3,2,3};
   for(int i=0;i<16;i++)key(chord[arp[i%8]],time+.5*i,.036*e*(i%4==0?1.28:.63),.63*sin(i*2.91),.28);
  }
  if(j>=3&&j<=9){
   bow(chord[0]+24,time-.75,8.9,.062*e,.91,.1,2.);
   footfall(time,.099*e);footfall(time+4.,.073*e);
  }
 }
 for(auto m:{8.,15.,23.,33.,41.,48.,57.,64.,74.,85.,96.,110.})atmosphere(m-7.1,10.,.94,m==41.?2.1:.9);
 for(auto m:{.76,23.98,43.45,60.17,63.94,98.61,112.16})footfall(m,.123);
 reverberate();
 double largest=0;
 for(int i=0;i<N;i++)for(int j=0;j<2;j++){
  direct[j][i]=tanh(direct[j][i]*1.65)*S(i/(hz*1.5))*S((N-i)/(hz*6.));
  largest=max(largest,abs(double(direct[j][i])));
 }
 vector<float> out(2*N);
 for(int i=0;i<N;i++)for(int j=0;j<2;j++)out[2*i+j]=direct[j][i]*(.844/largest);
 fwrite(out.data(),sizeof(float),2*N,stdout);
}
