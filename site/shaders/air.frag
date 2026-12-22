in vec2 uv;
uniform sampler2D src;
out vec4 frag;
void main(){
 frag=texture(src,uv);
}
