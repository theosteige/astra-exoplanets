// Offscreen macOS renderer for the interactive site's exact shader programs.
// Reads one frame of draw calls per line and writes bottom-up RGBA frames to stdout.
#define GL_SILENCE_DEPRECATION
#import <Foundation/Foundation.h>
#include <OpenGL/OpenGL.h>
#include <OpenGL/gl3.h>
#include <algorithm>
#include <chrono>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <vector>
#include <png.h>
#include <jpeglib.h>
using namespace std;
using timer=chrono::steady_clock;
int width,height;
#include "titles.h"
struct Pass { GLuint fbo=0,attachment=0; int w,h; };
map<int,Pass> pass;
map<string,GLuint> tex;
struct Uniform { string key; GLenum type; GLint location; };
struct Program { GLuint name; vector<Uniform> vars; };
map<string,Program> programs;
GLuint vao=0,particles=0;
GLint starsCount=0;
void check(const string& msg){
 GLenum err=glGetError();
 if(err){cerr<<msg<<" GL error "<<err<<"\n";exit(2);}
}
string contents(string path){
 ifstream f(path,ios::binary);if(!f){cerr<<"Missing "<<path<<"\n";exit(1);}
 ostringstream ss;ss<<f.rdbuf();return ss.str();
}
void device(){
 CGLPixelFormatAttribute a[]={kCGLPFAOpenGLProfile,(CGLPixelFormatAttribute)kCGLOGLPVersion_GL4_Core,kCGLPFAAccelerated,CGLPixelFormatAttribute(0)};
 CGLPixelFormatObj p;GLint n=0;
 CGLContextObj ctx;
 if(CGLChoosePixelFormat(a,&p,&n)||!n||CGLCreateContext(p,nullptr,&ctx)||CGLSetCurrentContext(ctx)){cerr<<"Offscreen graphics unavailable\n";exit(3);}
 CGLDestroyPixelFormat(p);
 cerr<<glGetString(GL_RENDERER)<<" / "<<glGetString(GL_SHADING_LANGUAGE_VERSION)<<" / "<<width<<" × "<<height<<"\n";
 glGenVertexArrays(1,&vao);glBindVertexArray(vao);
 for(int j=-1;j<6;j++){
  Pass buffer;
  buffer.w=max(1,width>>max(j,0));buffer.h=max(1,height>>max(j,0));
  glGenFramebuffers(1,&buffer.fbo);glBindFramebuffer(GL_FRAMEBUFFER,buffer.fbo);
  glGenTextures(1,&buffer.attachment);glBindTexture(GL_TEXTURE_2D,buffer.attachment);
  glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MIN_FILTER,GL_LINEAR);
  glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MAG_FILTER,GL_LINEAR);
  glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_S,GL_CLAMP_TO_EDGE);
  glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_CLAMP_TO_EDGE);
  glTexImage2D(GL_TEXTURE_2D,0,j<0?GL_RGBA8:GL_RGBA16F,buffer.w,buffer.h,0,GL_RGBA,GL_FLOAT,0);
  glFramebufferTexture2D(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,GL_TEXTURE_2D,buffer.attachment,0);
  if(glCheckFramebufferStatus(GL_FRAMEBUFFER)!=GL_FRAMEBUFFER_COMPLETE)exit(4);
  pass[j]=buffer;tex["fb"+to_string(j)]=buffer.attachment;
 }
 string stars=contents("qa/stars.bin");
 starsCount=int(stars.size()/32);
 GLuint buf;glGenVertexArrays(1,&particles);
 glBindVertexArray(particles);
 glGenBuffers(1,&buf);glBindBuffer(GL_ARRAY_BUFFER,buf);
 glBufferData(GL_ARRAY_BUFFER,stars.size(),stars.data(),GL_STATIC_DRAW);
 for(int a=0;a<2;a++){
  glEnableVertexAttribArray(a);
  glVertexAttribPointer(a,4,GL_FLOAT,GL_FALSE,32,(void*)uintptr_t(a*16));glVertexAttribDivisor(a,1);
 }
 glBindVertexArray(vao);
 check("device");
}
void asset(string key){
 const bool isRing=key=="ring",volume=key=="density";
 string path="assets/"+key+(isRing?".png":".jpg");
 int w,h;vector<unsigned char> src;
 if(isRing){
  png_image im={};im.version=PNG_IMAGE_VERSION;
  if(!png_image_begin_read_from_file(&im,path.c_str()))exit(5);
  im.format=PNG_FORMAT_RGBA;w=im.width;h=im.height;src.resize(PNG_IMAGE_SIZE(im));
  if(!png_image_finish_read(&im,nullptr,src.data(),0,nullptr))exit(5);
  png_image_free(&im);
 }else{
  jpeg_decompress_struct dec; jpeg_error_mgr errors;
  dec.err=jpeg_std_error(&errors);
  jpeg_create_decompress(&dec);
  FILE* f=fopen(path.c_str(),"rb");if(!f){cerr<<"No "<<path<<"\n";exit(6);}
  jpeg_stdio_src(&dec,f);jpeg_read_header(&dec,TRUE);dec.out_color_space=JCS_RGB;
  jpeg_start_decompress(&dec);w=dec.output_width;h=dec.output_height;src.resize(w*h*3);
  while(dec.output_scanline<dec.output_height){auto row=src.data()+w*3*dec.output_scanline;jpeg_read_scanlines(&dec,&row,1);}
  jpeg_finish_decompress(&dec);jpeg_destroy_decompress(&dec);fclose(f);
 }
 GLuint name;glGenTextures(1,&name);tex[key]=name;
 GLenum target=volume?GL_TEXTURE_3D:GL_TEXTURE_2D;
 glBindTexture(target,name);
 glTexParameteri(target,GL_TEXTURE_WRAP_S,GL_REPEAT);
 glTexParameteri(target,GL_TEXTURE_WRAP_T,volume||key=="cloud"||key=="plasma"?GL_REPEAT:GL_CLAMP_TO_EDGE);
 glTexParameteri(target,GL_TEXTURE_MIN_FILTER,GL_LINEAR_MIPMAP_LINEAR);
 glTexParameteri(target,GL_TEXTURE_MAG_FILTER,GL_LINEAR);
 if(key=="azure"||key=="earth"||key=="cloud")glTexParameterf(target,0x84FE,4.f);
 if(volume){
  if(w!=2048||h!=1024)exit(7);
  vector<unsigned char> v(src.size());
  for(int z=0;z<128;z++)for(int y=0;y<128;y++){
   int dst=(z*128+y)*128,offset=((z/16)*128+y)*w+(z%16)*128;
   memcpy(v.data()+3*dst,src.data()+3*offset,3*128);
  }
  glTexImage3D(target,0,GL_RGB8,128,128,128,0,GL_RGB,GL_UNSIGNED_BYTE,v.data());
 }else glTexImage2D(target,0,isRing?GL_RGBA8:GL_RGB8,w,h,0,isRing?GL_RGBA:GL_RGB,GL_UNSIGNED_BYTE,src.data());
 glGenerateMipmap(target);check(key);
}
void compile(string key){
 string frag=key,pre,vertex=key=="sparks"?"sparks":"quad";
 if(key=="earth"||key=="azure"||key=="moon"||key=="saturn"||key=="silhouette"){
  frag="world";pre=key;for(char& c:pre)c=toupper(c);
  pre="#define "+pre+"\n";
 }
 string base=contents("shaders/base.glsl");
 while(base.find("precision ")==0)base=base.substr(base.find('\n')+1);
 string source="#version 410 core\n";
 GLuint obj=glCreateProgram();
 for(int k=0;k<2;k++){
  string path=k?frag+".frag":vertex+".vert";
  string s=source+(k?"#define FRAG\n":"")+base+"\n"+(k?pre:"")+contents("shaders/"+path);
  GLuint sh=glCreateShader(k?GL_FRAGMENT_SHADER:GL_VERTEX_SHADER);
  const char *a=s.c_str();glShaderSource(sh,1,&a,nullptr);glCompileShader(sh);
  GLint result=0;glGetShaderiv(sh,GL_COMPILE_STATUS,&result);
  if(!result){char log[4096];glGetShaderInfoLog(sh,sizeof log,nullptr,log);cerr<<key<<" "<<path<<" "<<log<<"\n";exit(8);}
  glAttachShader(obj,sh);glDeleteShader(sh);
 }
 glLinkProgram(obj);GLint ok;glGetProgramiv(obj,GL_LINK_STATUS,&ok);
 if(!ok){char log[4096];glGetProgramInfoLog(obj,sizeof log,nullptr,log);cerr<<key<<" "<<log<<"\n";exit(9);}
 GLint count;glGetProgramiv(obj,GL_ACTIVE_UNIFORMS,&count);
 Program prog;prog.name=obj;
 for(int j=0;j<count;j++){
  char var[256];GLint size;GLenum type;glGetActiveUniform(obj,j,256,nullptr,&size,&type,var);
  prog.vars.push_back({var,type,glGetUniformLocation(obj,var)});
 }
 programs[key]=prog;
}
void render(NSArray* batch){
 for(NSArray* call in batch){
  int fb=[call[0] intValue];auto& f=pass.at(fb);
  glBindFramebuffer(GL_FRAMEBUFFER,f.fbo);glViewport(0,0,f.w,f.h);
  const string key=[call[1] UTF8String],mode=[call[2] UTF8String];
  if(programs.find(key)==programs.end())compile(key);
  auto& prog=programs.at(key);
  glUseProgram(prog.name);
  NSDictionary *params=call[3],*images=call[4];
  int slot=0;
  for(auto& u:prog.vars){
   NSString *name=[NSString stringWithUTF8String:u.key.c_str()];
   GLint loc=u.location;id val=params[name];
   if(u.type==GL_SAMPLER_2D||u.type==GL_SAMPLER_3D){
    const string image=[(images[name]?:name) UTF8String];
    if(tex.find(image)==tex.end()){cerr<<"Texture missing "<<image<<" in "<<key<<"\n";exit(7);}
    glActiveTexture(GL_TEXTURE0+slot);glBindTexture(u.type==GL_SAMPLER_3D?GL_TEXTURE_3D:GL_TEXTURE_2D,tex.at(image));
    glUniform1i(loc,slot++);
   }else if(u.key=="screen")glUniform2f(loc,width,height);
   else if(u.type==GL_FLOAT)glUniform1f(loc,[val floatValue]);
   else{
    NSArray* arr=val;
    GLfloat v[16]={};
    if(arr.count>16)exit(11);
    for(unsigned i=0;i<arr.count;i++)v[i]=[arr[i] floatValue];
    if(u.type==GL_FLOAT_VEC2)glUniform2fv(loc,1,v);
    if(u.type==GL_FLOAT_VEC3)glUniform3fv(loc,1,v);
    if(u.type==GL_FLOAT_VEC4)glUniform4fv(loc,1,v);
    if(u.type==GL_FLOAT_MAT3)glUniformMatrix3fv(loc,1,GL_FALSE,v);
   }
  }
  if(mode=="fill")glDisable(GL_BLEND);
  else{glEnable(GL_BLEND);glBlendFunc(GL_ONE,mode=="add"?GL_ONE:GL_ONE_MINUS_SRC_ALPHA);}
  if(key=="sparks"){
   glBindVertexArray(particles);
   glDrawArraysInstanced(GL_TRIANGLE_STRIP,0,4,starsCount);
   glBindVertexArray(vao);
  }else glDrawArrays(GL_TRIANGLE_STRIP,0,4);
  check(key);
 }
}
int main(int argc,char**argv){
 if(argc<3)return 1;
 width=atoi(argv[1]);height=atoi(argv[2]);
 device();
 for(string s:{"earth","normal","cloud","lights","specular","density","moon","saturn","ring","azure","galaxy","sky","plasma"})asset(s);
 auto start=timer::now();int count=0;string line;
 vector<unsigned char> pixels(width*height*4);
 while(getline(cin,line)){
  @autoreleasepool{
   NSData *json=[NSData dataWithBytesNoCopy:line.data() length:line.size() freeWhenDone:NO];
   NSDictionary *data=[NSJSONSerialization JSONObjectWithData:json options:0 error:nil];
   if(!data||!data[@"batch"])return 12;
   render(data[@"batch"]);
   glReadPixels(0,0,width,height,GL_RGBA,GL_UNSIGNED_BYTE,pixels.data());check("read");
   if(argc>3&&string(argv[3])=="captions")paintTitles(data,pixels.data());
   if(fwrite(pixels.data(),1,pixels.size(),stdout)!=pixels.size())return 13;
   count++;
   if(count%180==0)cerr<<count<<" frames, "<<count/chrono::duration<double>(timer::now()-start).count()<<" fps\n";
  }
 }
 cerr<<"Rendered "<<count<<" frames in "<<chrono::duration<double>(timer::now()-start).count()<<" s\n";
}
