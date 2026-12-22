in vec2 P;
uniform mat3 surface;
uniform sampler2D band;
uniform vec3 sunDir;
uniform float front,alpha;
out vec4 frag;
void main(){
 vec2 loc=(P-box.xy)*2.38/box.z;
 vec3 flatN=surface*vec3(loc,0.);
 vec3 axis=surface[2];
 float z=-flatN.y/axis.y;
 float isFront=front*z;
 vec3 pt=flatN+axis*z;
 float r=length(pt);
 float width=fwidth(r);
 vec3 L=surface*sunDir;
 float shadow=smoothstep(.955,1.045,length(pt+max(0.,-dot(pt,L))*L));
 vec4 ring=textureGrad(band,vec2((r-1.16)/1.17,.5),vec2(dFdx(r)/1.17,0.),vec2(dFdy(r)/1.17,0.));
 if(r<1.16||r>2.33||isFront<0.)discard;
 float pattern=.97+.033*sin(613.*r)*exp(-370.*width)+.038*sin(108.*r);
 vec3 sand=mix(ring.rgb,ring.rgb*ring.rgb,.45)*pattern;
 vec3 c=vec3(1.23,1.05,.89)*sand*(.55+.42*abs(L.y))*(.026+.96*shadow);
 c*=mix(.47,1.,smoothstep(-.25,.25,L.y*axis.y));
 float a=ring.a*alpha;
 frag=vec4(c*a,a);
}
