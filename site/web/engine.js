// WebGL 2. Positions in the camera plane are expressed in screen heights.
const $=id=>document.getElementById(id),pi=Math.PI,tau=2*pi,sin=Math.sin,cos=Math.cos
const clamp=(v,a=0,b=1)=>Math.max(a,Math.min(b,v)),mix=(a,b,u)=>a+(b-a)*u
const smooth=u=>(u=clamp(u),u*u*(3-2*u))
const ease=(a,b,x)=>smooth((x-a)/(b-a))
const unit=v=>{let k=1/(Math.hypot(...v)||1);return v.map(x=>x*k)}
const rotX=a=>[1,0,0,0,cos(a),sin(a),0,-sin(a),cos(a)]
const rotY=a=>[cos(a),0,-sin(a),0,1,0,sin(a),0,cos(a)]
const rotZ=a=>[cos(a),sin(a),0,-sin(a),cos(a),0,0,0,1]
const mat=(...matrices)=>matrices.reduce((A,B)=>B.map((_,i)=>A[i%3]*B[i-i%3]+A[i%3+3]*B[i-i%3+1]+A[i%3+6]*B[i-i%3+2]))
const basis=(lon,lat,roll)=>mat(rotY(lon),rotX(-lat),rotZ(roll))
const seedRand=s=>()=>((s=Math.imul(s,1664525)+1013904223>>>0)/4294967296)
function raster(canvas){
 const gl=canvas.getContext('webgl2',{antialias:false,alpha:false,depth:false,stencil:false,preserveDrawingBuffer:false,powerPreference:'high-performance'})
 if(!gl)throw Error('WebGL 2 unavailable')
 const cut=gl.getParameter(gl.MAX_TEXTURE_SIZE)
 const fp=!!gl.getExtension('EXT_color_buffer_float'),aniso=gl.getExtension('EXT_texture_filter_anisotropic')
 const program={},tex={},loaded={},frame=[],mono=new Set(['cloud','lights','specular'])
 const vao=gl.createVertexArray()
 let w=1,h=1,asp=1,t=0
 function shader(stage,src){
  const obj=gl.createShader(stage)
  gl.shaderSource(obj,'#version 300 es\n' + (stage===gl.FRAGMENT_SHADER?'#define FRAG\n':'')+shaders['base.glsl']+'\n'+src)
  gl.compileShader(obj);return obj
 }
 function link(key,frag=key,vert='quad',def=''){
  const fs=shader(gl.FRAGMENT_SHADER,def+'\n'+shaders[frag+'.frag'])
  const vs=shader(gl.VERTEX_SHADER,shaders[vert+'.vert'])
  const p=gl.createProgram()
  gl.attachShader(p,vs);gl.attachShader(p,fs);gl.linkProgram(p)
  program[key]={p,vs,fs}
 }
 function init({p,vs,fs},key){
  if(!gl.getProgramParameter(p,gl.LINK_STATUS)){
   throw Error(key+' '+[gl.getProgramInfoLog(p),gl.getShaderInfoLog(fs),gl.getShaderInfoLog(vs)].join(' '))
  }
  gl.deleteShader(fs);gl.deleteShader(vs)
  let uniforms=[]
  for(let i=0;i<gl.getProgramParameter(p,gl.ACTIVE_UNIFORMS);i++){
   let {name,type}=gl.getActiveUniform(p,i),loc=gl.getUniformLocation(p,name)
   uniforms.push([name,type,loc])
  }
  return uniforms
 }
 for(let key of ['sky','blur','end','sun','flare','rings','orbit','mist','air'])link(key)
 for(let def of ['earth','azure','moon','saturn','silhouette'])link(def,'world','quad','#define '+def.toUpperCase())
 link('sparks','sparks','sparks')
 const stars=makeStars(),count=stars.length/8
 gl.bindVertexArray(vao)
 gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer())
 gl.bufferData(gl.ARRAY_BUFFER,stars,gl.STATIC_DRAW)
 for(let j=0;j<2;j++){
  gl.enableVertexAttribArray(j);gl.vertexAttribPointer(j,4,gl.FLOAT,false,32,j*16);gl.vertexAttribDivisor(j,1)
 }
 gl.bindVertexArray(null)
 function volume(data){
  const tmp=document.createElement('canvas')
  tmp.width=2048;tmp.height=1024
  const g=tmp.getContext('2d')
  g.drawImage(data,0,0,2048,1024)
  const pixels=g.getImageData(0,0,2048,1024).data,buffer=new Uint8Array(128*128*128*4)
  for(let z=0;z<128;z++)for(let y=0;y<128;y++){
   const row=(((z>>4)*128+y)*2048+(z&15)*128)*4
   buffer.set(pixels.subarray(row,row+512),(z*128+y)*512)
  }
  const target=gl.TEXTURE_3D
  tex.density=gl.createTexture()
  gl.bindTexture(target,tex.density)
  gl.texParameteri(target,gl.TEXTURE_MAG_FILTER,gl.LINEAR)
  gl.texParameteri(target,gl.TEXTURE_MIN_FILTER,gl.LINEAR_MIPMAP_LINEAR)
  gl.texImage3D(target,0,gl.RGBA8,128,128,128,0,gl.RGBA,gl.UNSIGNED_BYTE,buffer)
  gl.generateMipmap(target)
 }
 function upload(img,key){
  if(key==='density')return volume(img)
  const texture=gl.createTexture()
  gl.bindTexture(gl.TEXTURE_2D,texture)
  gl.pixelStorei(gl.UNPACK_COLORSPACE_CONVERSION_WEBGL,gl.NONE)
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.REPEAT)
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,['plasma','cloud'].includes(key)?gl.REPEAT:gl.CLAMP_TO_EDGE)
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR)
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR_MIPMAP_LINEAR)
  if(aniso&&['earth','cloud','azure'].includes(key))gl.texParameterf(gl.TEXTURE_2D,aniso.TEXTURE_MAX_ANISOTROPY_EXT,Math.min(4,gl.getParameter(aniso.MAX_TEXTURE_MAX_ANISOTROPY_EXT)))
  if(mono.has(key))gl.texImage2D(gl.TEXTURE_2D,0,gl.R8,gl.RED,gl.UNSIGNED_BYTE,img)
  else gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,gl.RGBA,gl.UNSIGNED_BYTE,img)
  gl.generateMipmap(gl.TEXTURE_2D)
  if(gl.getError()!==gl.NO_ERROR){
   gl.deleteTexture(texture)
   throw Error('Unable to allocate texture '+key)
  }
  if(tex[key])gl.deleteTexture(tex[key])
  tex[key]=texture
 }
 async function load(key,limit,url=files[key]){
  let image=new Image()
  await new Promise((done,fail)=>{image.onload=done;image.onerror=()=>fail(Error('Could not load '+key));image.src=url})
  let source=image
  if(image.width>Math.min(cut,limit)){
   let off=document.createElement('canvas')
   off.width=Math.min(limit,cut);off.height=Math.round(image.height*off.width/image.width)
   let g=off.getContext('2d');g.imageSmoothingQuality='high';g.drawImage(image,0,0,off.width,off.height)
   source=off
  }
  upload(source,key);loaded[key]=source.width
  if(source!==image)source.width=source.height=1
 }
 function resize(x,y){
  if(w===x&&h===y)return
  w=canvas.width=x;h=canvas.height=y;asp=x/y
  for(const {id,target} of frame){gl.deleteFramebuffer(id);gl.deleteTexture(target)}
  frame.length=0
  for(let j=0;j<6;j++){
   const a=Math.max(1,x>>j),b=Math.max(1,y>>j)
   let id=gl.createFramebuffer(),target=gl.createTexture()
   gl.bindTexture(gl.TEXTURE_2D,target)
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE)
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE)
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.LINEAR)
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.LINEAR)
   gl.texStorage2D(gl.TEXTURE_2D,1,fp?gl.RGBA16F:gl.RGBA8,a,b)
   gl.bindFramebuffer(gl.FRAMEBUFFER,id)
   gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,target,0)
   if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('Framebuffer failed')
   frame.push({id,target,a,b})
  }
 }
 function bind(i){
  let target=frame[i]
  gl.bindFramebuffer(gl.FRAMEBUFFER,target?.id||null)
  gl.viewport(0,0,target?.a||w,target?.b||h)

 }
 function draw(key,{uniforms={},images={},mode='over',box=[0,0,asp/2,.5]}={}){
  let p=program[key];if(!p.fields)p.fields=init(p,key)
  gl.useProgram(p.p)
  let slot=0
  let values={screen:[w,h],t,box,...uniforms}
  for(let [tag,type,loc] of p.fields){
   let v=values[tag]
   if(type===gl.SAMPLER_2D||type===gl.SAMPLER_3D){
    let ref=images[tag]??tag,texture=typeof ref==='string'?tex[ref]:ref
    if(!texture)throw Error('Missing texture '+ref+' for '+key)
    gl.activeTexture(gl.TEXTURE0+slot);gl.bindTexture(type===gl.SAMPLER_3D?gl.TEXTURE_3D:gl.TEXTURE_2D,texture);gl.uniform1i(loc,slot++)
   }else if(type===gl.FLOAT)gl.uniform1f(loc,v??0)
   else if(type===gl.FLOAT_VEC2)gl.uniform2fv(loc,v)
   else if(type===gl.FLOAT_VEC3)gl.uniform3fv(loc,v)
   else if(type===gl.FLOAT_VEC4)gl.uniform4fv(loc,v)
   else if(type===gl.FLOAT_MAT3)gl.uniformMatrix3fv(loc,false,v)
  }
  if(mode==='fill')gl.disable(gl.BLEND)
  else{gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,mode==='add'?gl.ONE:gl.ONE_MINUS_SRC_ALPHA)}
  if(key==='sparks'){
   gl.bindVertexArray(vao);gl.drawArraysInstanced(gl.TRIANGLE_STRIP,0,4,count);gl.bindVertexArray(null)
  }else gl.drawArrays(gl.TRIANGLE_STRIP,0,4)
 }
 return {gl,load,resize,loaded,...passes(draw,bind,frame,time=>{t=time})}
}
