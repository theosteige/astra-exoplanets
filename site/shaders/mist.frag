in vec2 P;
out vec4 frag;
uniform sampler3D density;
uniform vec2 fog,gaze;
// Light emitted in the dust is attenuated by the material in front of it.
vec3 radiance(vec3 toLight,vec3 dir,vec3 tint,float transmittance){
 float z=dot(dir,toLight);
 if(z<=0.)return vec3(0.);
 vec3 q=toLight-dir*z;
 float d=length(q);
 float core=.011/(.000004+powp(d*7.2,1.9));
 float wings=.23*exp(-d*4.9)+.117*exp(-d*1.87);
 float streak=gauss(q.y*424./z)*exp(-abs(q.x)*7.);
 float pulse=gauss(q.x*192./z)*exp(-abs(q.y)*19.);
 float sparkle=(.163*streak+.094*pulse);
 float strength=smoothstep(.12,.96,z)*(1.-smoothstep(2.2,3.5,z));
 return tint*(core+wings+sparkle)*strength*transmittance;
}
// A moving volume between two fixed light sources. Absorbing dust is accumulated
// front to back in a half-resolution target and composited with the star atlas.
void main(){
 float v=fog.x;
 vec2 look=P-gaze;
 vec3 eye=vec3(.42*sin(v*5.8),.24*cos(v*4.82),v*5.55-1.05);
 vec3 D=normalize(vec3(turn(.42*cos(5.2*v))*look,.96));
 eye.xy+=.22*D.xy;
 vec3 haze=vec3(0.);
 float tr=1.;
 float stepSize=.096;
 float throughCold=1.,throughWarm=1.;
 float rnd=hash(gl_FragCoord.xy);
 vec3 cold=vec3(-.49,.28,2.55);
 vec3 warm=vec3(.54,-.29,3.87);
 for(int i=0;i<34;i++){
  float k=(float(i)+.6+.62*rnd)*stepSize;
  vec3 s=eye+D*k;
  float a=length(s-cold),b=length(s-warm);
  float window=smoothstep(-.41,.72,s.z)*(1.-smoothstep(3.8,5.05,s.z));
  vec3 p=s*vec3(.319,.361,.264)+vec3(.267,.61,.452);
  vec3 warp=textureLod(density,p*.765,.68).rgb-.5;
  p+=.275*warp;
  vec3 low=textureLod(density,p,.56).rgb;
  vec3 high=textureLod(density,p*3.27+low.g*.092,.26).rgb;
  vec3 curl=textureLod(density,p*8.28+low.bgr*.41+high.gbr*.094,.49).rgb;
  float cloud=low.r*.71+low.b*.28+high.r*.255+high.g*.106+curl.r*.109-.237;
  float sheet=s.y+.27*s.x-.67*cos(.9*s.z)-.36+.71*warp.r;
  float thickness=exp(-1.46*sheet*sheet)*window;
  float opacity=smoothstep(.434,.694,cloud)*thickness;
  float extinction=opacity*stepSize*(2.54+2.03*low.g)*smoothstep(.09,.68,k)*(1.-smoothstep(2.34,3.32,k));
  float T=exp(-extinction);
  vec3 icy=vec3(.026,.314,.917)*powp(.46+high.b*.86,2.)*exp(-a*.86)/(a*a+.15);
  vec3 rose=vec3(1.037,.218,.054)*exp(-b*.79)/(b*b+.082);
  float caustic=powp(1.-abs(high.g-.49),5.);
  vec3 emission=icy+rose+vec3(.677,.55,.355)*powp(1.25-min(a,b),2.)*.83;
  float inner=abs(cloud-.571+.084*curl.g);
  float vein=gauss(inner*32.)*.91+gauss(inner*8.)*.49;
  float shadow=powp(1.06-low.b*.88,4.)*(.19+caustic*.88)*(.41+vein*1.8)*(.53+1.4*curl.g);
  shadow*=smoothstep(.22,.31,high.r+.19*low.g);
  shadow*=powp(sat(.19+1.29*high.b),1.5);
  float filament=powp(sat(1.-abs(.48-low.r+.061*curl.b+.105*(high.b-.58))*16.),4.);
  vec3 edge=(icy*.73+rose*1.86)*filament*(.28+1.45*high.r)*(.27+curl.r);
  float litSide=.28+1.2*smoothstep(.49,.83,low.b+abs(high.g-.5)*.34);
  haze+=tr*(1.-T)*(emission*shadow*1.19+edge*litSide+vec3(.0005,.001,.002));
  tr*=T;
  if(s.z<cold.z)throughCold=tr;
  if(s.z<warm.z)throughWarm=tr;
 }
 haze+=radiance(cold-eye,D,vec3(.29,.83,1.45),.13+.87*throughCold);
 haze+=radiance(warm-eye,D,vec3(1.37,.48,.121),.13+.87*throughWarm);
 float tunnel=1.-gauss(length(look)*5.6)*.81;
 frag=vec4(haze*tunnel,.94*(1.-tr)*tunnel)*fog.y;
}
