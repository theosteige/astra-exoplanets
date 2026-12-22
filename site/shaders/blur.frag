in vec2 uv;
uniform sampler2D src;
uniform float cutoff;
out vec4 frag;
void main(){
 vec2 s=1./vec2(textureSize(src,0));
 vec3 a=texture(src,uv).rgb*4.;
 a+=texture(src,uv+s.xy).rgb+texture(src,uv-s.xy).rgb;
 a+=texture(src,uv+vec2(s.x,-s.y)).rgb+texture(src,uv+vec2(-s.x,s.y)).rgb;
 a*=.125;
 float br=max(a.r,max(a.g,a.b));
 a*=mix(1.,smoothstep(.18,1.24,br),cutoff);
 frag=vec4(a,1.);
}
