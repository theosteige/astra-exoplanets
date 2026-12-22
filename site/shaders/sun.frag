in vec2 P;
uniform vec3 sun;
uniform sampler2D plasma;
uniform sampler3D density;
uniform float alpha,heat;
out vec4 frag;
void main(){
 vec2 q=(P-sun.xy)/sun.z;
 float r=length(q),d=r-1.;
 if(d>1.53)discard;
 float z=sqrt(max(0.,1.-dot(q,q)));
 vec3 n=normalize(vec3(q,z));
 float w=1./(screen.y*sun.z);
 vec2 loc=sphereUV(n)+vec2(t*.00142,0.);
 vec3 flow=field(plasma,loc*vec2(2.,1.)+vec2(.0008*t,sin(.065*t)*.018)).rgb;
 vec2 v=loc+vec2(.0029,.0068)*(flow.gr-.5);
 vec3 g=field(plasma,v).rgb;
 vec3 b=field(plasma,loc.yx*vec2(3.,1.)+t*.00061).rgb;
 vec3 tide=textureLod(density,n*1.18+t*.00175,.18).rgb;
 float fieldStrength=powp(smoothstep(.61,.95,.46*g.g+.59*tide.r+.1*flow.g),2.);
 float cluster=smoothstep(.667,.795,tide.r+.24*g.g+.074*flow.g-.049);
 float arc=powp(1.-abs(sin(13.*tide.g+3.6*g.g+.7*flow.r)),4.);
 float darkWell=smoothstep(.71,.89,.57*tide.b+.48*g.g+.061*g.b+.04*b.r)*cluster;
 float vein=.46*g.b*cluster+.67*arc*fieldStrength;
 float hot=clamp(.98*g.r+.24*b.r+.25*g.g+.29*flow.g-.329,.01,1.42);
 float cell=powp(hot,2.67);
 float rim=.31+.81*powp(z,.51);
 float spot=1.-.967*darkWell;
 vec3 star=mix(vec3(.85,.102,.009),vec3(1.25,.324,.077),heat)
          *(.358+.592*hot+.298*flow.g)*vec3(1.53,1.12,.94);
 star+=mix(vec3(.804,.337,.061),vec3(1.04,.682,.23),heat)*cell;
 star+=vec3(2.8,1.09,.34)*(vein*1.36+cluster*.079*cell);
 star*=spot*rim;
 star+=vec3(.19,.059,.012)*g.b;
 float azimuth=atan(q.y,q.x)/TAU+.5,h=max(0.,d);
 vec2 polar=vec2(azimuth,h*.534);
 vec3 strands=field(plasma,polar+vec2(t*.00031,.21-t*.005)).rgb;
 vec3 curls=field(plasma,polar*vec2(3.,.29)+vec2(-t*.001,t*.006)).rgb;
 vec3 ion=textureLod(density,vec3(n.xy*2.3,h*2.1-.013*t),.28).rgb;
 float jet=powp(sat((ion.r*.42+strands.g*.61+curls.r*.28+.18*ion.g)*.91),2.4);
 float spike=exp(-h*14./(.14+.81*jet))*(.46+.72*curls.g);
 float corona=exp(-h*5.)*(.021+.18*jet+.08*strands.b)*(.35+.88*tide.g);
 float loops=0.;
 if(d>-.04&&d<.491){
  float ab=fract(azimuth+.019*t*.021);
  for(int k=0;k<8;k++){
   float fk=float(k);
   float az=fract(ab-.6237*fk+.5)-.5;
   float phase=.52+.48*sin(t*(.103+.031*sin(fk))+fk*23.);
   float angle=(.1+sin(fk*17.1+.125*t))*phase;
   float rad=.016+.041*phase+.027*sin(fk*7.2)*phase;
   float dx=az*TAU+h*angle;
   float dy=d*(.6+.28*sin(23.81*fk));
   float bent=length(vec2(dx,dy)+.007*(ion.rg-.5));
   float orbital=(bent-rad)+.009*(strands.r+2.*curls.g-1.15);
   float threads=gauss(orbital*288.)+.56*gauss((orbital+.0066)*471.);
   float ext=gauss(orbital*69.);
   float knots=smoothstep(.153,.68,curls.g+.32*strands.g-.42*tide.g);
   loops+=(threads*.84+.272*ext)*knots*(.37+1.7*phase)*exp(-h*4.);
  }
 }
 float surface=1.-smoothstep(-.6*w,.67*w,d);
 vec3 flare=vec3(2.8,.445,.042)*(spike+loops+corona);
 vec3 color=mix(flare,star,surface);
 color+=vec3(.88,.244,.022)*gauss((d+.004*strands.r)*326.)*.48;
 frag=vec4(color*alpha,surface*alpha);
}
