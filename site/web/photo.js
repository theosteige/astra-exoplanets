// Re-render at the display's aspect ratio into the same WebGL canvas. The DOM
// controls stay outside the picture and no image or camera data leaves the device.
function pngCredit(key,value){
 const text=new TextEncoder().encode(key+'\0'+value)
 const bytes=new Uint8Array(text.length+12),words=new DataView(bytes.buffer)
 words.setUint32(0,text.length)
 bytes.set([116,69,88,116],4) // tEXt
 bytes.set(text,8)
 let crc=0xffffffff
 for(let j=4;j<bytes.length-4;j++){
  crc^=bytes[j]
  for(let bit=0;bit<8;bit++)crc=(crc>>>1)^((crc&1)?0xedb88320:0)
 }
 words.setUint32(bytes.length-4,(crc^0xffffffff)>>>0)
 return bytes
}
function photoDimensions(width,height,light){
 const scale=Math.min((light?2560:4096)/Math.max(width,height),Math.sqrt((light?3686400:8294400)/width/height))
 return [Math.max(1,Math.round(scale*width)),Math.max(1,Math.round(scale*height))]
}
function photograph(width,height){
 const canvas=screenCanvas,previous=[canvas.width,canvas.height]
 const [w,h]=width&&height?[width,height]:photoDimensions(W,H,coarse.matches||navigator.deviceMemory<=4)
 const title=atWorld?'TOI-2215 / '+MODES[panel]+' / planet candidate':$('where').textContent
 const label=title.replace(/[^a-zA-Z0-9 .\/-]/g,'')
 return new Promise((resolve,reject)=>{
  try{
   gfx.resize(w,h)
   renderScene(state,W/H)
   canvas.toBlob(blob=>{
    if(!blob||blob.size<128){reject(Error('No image returned'));return}
    // Keep attribution with the still, including for screenshots without the UI.
    const out=new Blob([blob.slice(0,33),
     pngCredit('Title',label),
     pngCredit('Description','Artistic rendering. The TOI-2215 signal is a planet candidate. Surface details and the travel path are speculative.'),
     pngCredit('Source','Maps adapted from Solar System Scope https://www.solarsystemscope.com/textures/ (CC BY 4.0 https://creativecommons.org/licenses/by/4.0/). Moon adapted from NASA SVS / Ernie Wright, CGI Moon Kit.'),
     blob.slice(33)],{type:'image/png'})
    resolve(out)
   },'image/png')
  }finally{
   gfx.resize(...previous);renderScene(state,W/H)
   lastFrame=performance.now();wake()
  }
 })
}
let takingPhoto=false
async function capture(){
 if(takingPhoto||!ready||lost)return
 const button=$('photo')
 takingPhoto=true;button.setAttribute('aria-busy','true')
 const name=atWorld?'TOI-2215-candidate-'+MODES[panel]:$('where').textContent.replaceAll(' ','-')
 try{
  const blob=await photograph()
  const a=document.createElement('a'),url=URL.createObjectURL(blob)
  a.href=url;a.download=name+'.png'
  a.hidden=true;box.appendChild(a);a.click();a.remove()
  setTimeout(()=>URL.revokeObjectURL(url),30000)
  button.classList.add('taken')
 }catch(e){
  console.warn('Snapshot unavailable',e)
  button.classList.add('photo-error')
 }finally{
  button.removeAttribute('aria-busy')
  setTimeout(()=>{button.classList.remove('taken','photo-error');takingPhoto=false},1250)
 }
}
