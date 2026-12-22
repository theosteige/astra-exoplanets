in vec2 uv;
uniform sampler2D src,soft,blur,glow,shimmer;
uniform float amount,mask;
in vec2 P;
uniform vec3 spot;
out vec4 frag;
vec3 film(vec3 c){
 vec3 s=1.-exp(-max(c,0.)*1.27);
 return pow(s,vec3(.477));
}
void main(){
 vec2 v=(uv-.5)*2.;
 vec3 c=texture(src,uv).rgb;
 vec3 b=texture(soft,uv).rgb*.085+texture(blur,uv).rgb*.144+texture(glow,uv).rgb*.204+texture(shimmer,uv).rgb*.21;
 float show=1.-mask*(1.-smoothstep(.61,1.09,distance(P,spot.xy)/max(spot.z,.00001)));
 c+=b*amount*show;
 c*=1.-.26*smoothstep(.34,1.92,dot(v,v));
 vec3 rgb=film(c);
 // Fine, stationary dither leaves the blacks clean on OLED displays.
 rgb+=(hash(gl_FragCoord.xy)-.5)*.007;
 frag=vec4(rgb,1.);
}
