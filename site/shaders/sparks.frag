in vec2 q;
in vec3 tint;
in float spark,trail;
out vec4 frag;
void main(){
 vec2 p=q*5.;
 float r=length(p),fall=1.-smoothstep(3.1,5.,r);
 float psf=exp(-r*r*13.)*1.28+.13*exp(-r*2.8)+.013*exp(-r*.93);
 float spike=smoothstep(1.06,2.7,spark)*.056*(gauss(p.x*10.)+gauss(p.y*10.))*exp(-r*.57);
 float streak=gauss(p.y*4.)*powp(1.-abs(q.x),1.5);
 float f=mix((psf+spike)*fall,streak*.47,smoothstep(0.,4.5,trail));
 frag=vec4(tint*f,1.);
}
