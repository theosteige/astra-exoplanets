layout(location=0) in vec4 star;
layout(location=1) in vec4 info;
uniform vec4 flight;
uniform vec2 gaze;
out vec2 q;
out vec3 tint;
out float spark,trail;
void main(){
 // Project each light in a repeating volume. At speed its projection stretches along the ray.
 float z=fract(star.z-flight.x);
 vec2 pos=turn(flight.z)*star.xy/(z+.012);
 float size=star.w,impact=smoothstep(0.,.26,z)*(1.-smoothstep(.8,1.,z));
 float f=.65+.24*sin(info.w+t*.77)+.105*sin(info.w*2.+t*1.51);
 float lum=size*size*(.35+f*.63)*impact;
 float pixelScale=clamp(pow(screen.y/826.,.74),.76,2.53);
 float r=(.72+size*.47)*(1.+.56/(z+.25))*pixelScale;
 vec2 H=vec2(screen.x/screen.y,1.)*.5;
 vec2 center=pos+gaze;
 float st=min(.29,flight.y*length(pos)*.264/(.4+z));
 trail=st*screen.y/r;
 spark=size;
 tint=info.rgb*lum*flight.w;
 q=vec2(gl_VertexID&1,gl_VertexID>>1)*2.-1.;
 vec2 dir=normalize(pos+vec2(1e-7)),side=vec2(-dir.y,dir.x);
 vec2 point=center+(dir*(q.x*(r*5./screen.y+st))+side*q.y*(r*5./screen.y));
 if(impact<.005||any(greaterThan(abs(center),H+vec2(.035+st))))point=vec2(5.);
 gl_Position=vec4(point/H,0.,1.);
}
