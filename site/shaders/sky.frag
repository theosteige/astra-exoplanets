in vec2 P;
out vec4 frag;
uniform sampler2D sky, galaxy;
uniform mat3 view;
uniform vec3 fly;
uniform float fov;
uniform vec2 gaze;
void main(){
 vec3 D=normalize(vec3(P-gaze,fov));
 vec3 V=view*D;
 vec2 a=sphereUV(V);
 vec2 b=a+vec2(.006, .020)+fly.xy;
 vec3 way=field(galaxy,a).rgb;
 vec3 dust=field(sky,b).rgb;
 vec3 wisps=field(sky,vec2(.64-b.x*.96,.936-b.y)+fly.xy*.55).rgb;
 vec3 deep=vec3(.000126,.00038,.00122)+vec3(.00019,.00083,.00206)*sat(.5+V.y);
 vec3 mixD=dust*vec3(.89,1.,1.11)+.59*wisps;
 vec3 core=way*vec3(.88,1.,1.17);
 vec3 v=deep+(mixD*mixD*.29+core*core*1.08+way*.035)*fly.z;
 frag=vec4(v,1.);
}
