// Build one GPU material from the NASA SVS CGI Moon Kit color and LOLA samples.
// R is luminance. G and B encode the east and north components of the surface normal.
#include <tiffio.h>
#include <cmath>
#include <vector>
#include <cstdio>
#include <algorithm>
using namespace std;
constexpr double pi=3.141592653589793;
struct Grid{
 int w,h,n;vector<unsigned short> data;
 Grid(const char*path,int w,int h,int n):w(w),h(h),n(n),data(w*h*n){
  TIFF* f=TIFFOpen(path,"r");if(!f)exit(1);
  if(TIFFScanlineSize(f)!=w*n*2)exit(2);
  for(int j=0;j<h;j++)if(TIFFReadScanline(f,data.data()+j*w*n,j,0)<0)exit(3);
  TIFFClose(f);
 }
 double at(int i,int j)const{
  int k=(clamp(j,0,h-1)*w+(i+w)%w)*n;
  return n==1?data[k]*.5:(.235*data[k]+.671*data[k+1]+.094*data[k+2])/65535.;
 }
 double sample(double u,double v)const{
  double x=u*w-.5,y=v*h-.5;int i=floor(x),j=floor(y);x-=i;y-=j;
  return (1-y)*((1-x)*at(i,j)+x*at(i+1,j))+y*((1-x)*at(i,j+1)+x*at(i+1,j+1));
 }
};
int main(){
 Grid color("media/lroc_color_16bit_srgb_4k.tif",4096,2048,3),topo("media/ldem_16_uint.tif",5760,2880,1);
 int w=4096,h=w/2;double e=1./5760.,dy=2*e,len=4*pi*e*1737400;
 printf("P6\n%d %d\n255\n",w,h);
 for(int j=0;j<h;j++)for(int i=0;i<w;i++){
  double u=(i+.5)/w,v=(j+.5)/h;
  double east=(topo.sample(u-e,v)-topo.sample(u+e,v))/(len*max(.065,sin(v*pi)));
  double north=(topo.sample(u,v+dy)-topo.sample(u,v-dy))/len;
  double brightness=color.at(i,j);
  for(auto f:{brightness,.5+east*1.21,.5+north*1.21})putchar(clamp(int(255*f+.5),0,255));
 }
}
