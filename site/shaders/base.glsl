precision highp float;
precision highp int;
precision highp sampler3D;
const float PI=3.141592653589793,TAU=6.283185307179586;
uniform float t;
uniform vec2 screen;
uniform vec4 box;
float sq(float x){return x*x;}
float sat(float x){return clamp(x,0.,1.);}
float powp(float x,float p){return pow(max(0.,x),p);}
float gauss(float x){return exp(-x*x);}
mat2 turn(float a){float s=sin(a),c=cos(a);return mat2(c,s,-s,c);}
float hash(vec2 p){
 vec3 p3=fract(p.xyx*vec3(.1031,.1030,.0973));
 p3+=dot(p3,p3.yzx+33.33);
 return fract((p3.x+p3.y)*p3.z);
}
vec2 sphereUV(vec3 n){
 return vec2(atan(n.x,n.z)/TAU+.5,.5-asin(clamp(n.y,-1.,1.))/PI);
}
vec2 gradUV(vec2 v){return vec2(v.x-round(v.x),v.y);}
#ifdef FRAG
vec4 field(sampler2D tex,vec2 uv){return textureGrad(tex,uv,gradUV(dFdx(uv)),gradUV(dFdy(uv)));}
#endif

