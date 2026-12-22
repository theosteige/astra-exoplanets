in vec2 P;
uniform vec3 path;
uniform vec4 orientation;
uniform vec3 ink;
out vec4 frag;
void main(){
 vec2 xy=turn(-orientation.x)*(P-path.xy)/path.z;
 xy.y/=orientation.y;
 float angle=atan(xy.y,xy.x);
 float localT=fract((angle-orientation.z)/TAU);
 float slope=length(xy);
 float fw=max(fwidth(slope),.00005);
 float curve=gauss((slope-1.)/fw*1.65);
 float wide=gauss((slope-1.)/fw*.28);
 float dash=gauss((fract(angle*120./TAU+.5)-.5)*20.);
 float past=exp(-localT*8.);
 float fall=clamp(.85+.31*sin(angle),.45,1.);
 float trace=curve*(.108+.55*past)+wide*past*.036;
 float ticks=dash*gauss((slope-1.)/fw*.65)*.026;
 float a=orientation.w*fall*(trace+ticks);
 frag=vec4(a*ink,a);
}
