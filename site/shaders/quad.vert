out vec2 P;
out vec2 uv;
void main(){
 vec2 q=vec2(gl_VertexID&1,gl_VertexID>>1);
 P=box.xy+(q*2.-1.)*box.zw;
 uv=q;
 gl_Position=vec4(P*2.*vec2(screen.y/screen.x,1),0.,1.);
}
