in vec2 P;
uniform vec3 sun;
uniform vec3 tint;
uniform vec3 shape;
out vec4 frag;
void main(){
 vec2 q=P-sun.xy;
 float size=sun.z, d=length(q),h=max(0.,d-size*.2);
 float resolved=smoothstep(.023,.13,size);
 h=mix(h,.7*size+max(0.,d-size)*.7,resolved);
 float soft=shape.x,wide=shape.y,exposure=shape.z;
 
 vec3 g=tint*(.098/(.023+pow(h/soft+.0005,1.68))+.026*exp(-h*5.5/wide));
 float attenuate=smoothstep(size*.57,size*1.3+.004,d);
 float rays=(.78+.21*sin(atan(q.y,q.x)*43.))*(.81+.19*sin(atan(q.y,q.x)*101.));
 g*=mix(.68,1.,attenuate)*(.83+.22*rays);
 g*=mix(1.,smoothstep(.78,1.23,d/size),resolved);
 float pixels=min(screen.y,999.);
 float strip=gauss(q.y*pixels*.75)*exp(-abs(q.x)/(wide*.37));
 float second=gauss(q.y*pixels*.17)*exp(-abs(q.x)/(wide*.18));
 float crossRay=gauss((q.y+q.x*.98)*pixels*.27)*gauss(q.x/(soft*.92));
 g+=tint*(.067*strip+.021*second+.005*crossRay)*attenuate;
 vec2 o=P+sun.xy*.72;
 g+=vec3(.07,.25,.4)*.03*gauss((length(o)-wide*.163)*135.)*gauss(length(o)*5.);
 g+=vec3(.095,.29,.52)*.018*gauss(length(P+sun.xy*.41)/(.055*wide));
 g+=vec3(.62,.26,.125)*.02*gauss(length(P+sun.xy*.94)/(.115*wide));
 frag=vec4(exposure*g,1.);
}
