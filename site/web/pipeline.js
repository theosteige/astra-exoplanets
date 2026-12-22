// Shared by the browser renderer and the optional offscreen film export.
function makeStars(count=16000){
 const rand=seedRand(888124)
 let stars=new Float32Array(count*8)
 for(let j=0;j<count;j++){
  let lum=rand()**11,size=rand()*.258+.125+1.38*lum*lum,temp=rand()
  if(rand()<.013)size+=1.08
  let col=temp<.13?[1.46,.78,.43]:temp>.45?[.7,.86,1.14]:[1.,.98,.91]
  stars.set([rand()*2.4-1.2,rand()*1.6-.8,rand(),size,...col,rand()*tau],j*8)
 }
 return stars
}
function passes(draw,bind,frame,setTime){
 function begin(time,view,fly,flight,gaze=[0,0],fov=1.12,fog=[0,0]){
  setTime(time);bind(0)
  draw('sky',{mode:'fill',uniforms:{view,fly,gaze,fov}})
  if(fog[1]>.0001){
   bind(1);draw('mist',{mode:'fill',uniforms:{fog,gaze}})
   bind(0);draw('air',{mode:'over',images:{src:frame[1].target}})
  }
  draw('sparks',{mode:'add',uniforms:{flight,gaze}})
 }
 function body(key,c,r,surface,sunDir,alpha=1,focal=2.7,detail=0){
  if(r<.00045||alpha<.0001)return
  const atmosphere=({earth:1,azure:1.26,saturn:.34})[key]||0,R=r*(1+atmosphere*.11)
  const uniforms={alpha,surface,sunDir,focal,atmosphere,detail},sat=key==='saturn'
  const ring=front=>draw('rings',{box:[...c,r*2.38,r*2.38],uniforms:{...uniforms,front},images:{band:'ring'}})
  if(sat)ring(-1)
  draw(key,{box:[...c,R,R],uniforms,images:{albedo:key,nightMap:'lights',clouds:'cloud',ocean:sat?'ring':'specular',normals:'normal'}})
  if(sat)ring(1)
 }
 function sun(c,r,heat=0,alpha=1){
  if(alpha>.0001)draw('sun',{box:[...c,r*2.65,r*2.65],uniforms:{sun:[...c,r],alpha,heat}})
 }
 function flare(c,r,soft,wide,exposure=1,tint=[1.,.54,.22]){
  if(exposure>.0001)draw('flare',{uniforms:{sun:[...c,r],tint,shape:[soft,wide,exposure]},mode:'add'})
 }
 function finish(amount=.55,spot=[0,0,0],mask=0){
  for(let j=1;j<6;j++){
   bind(j);draw('blur',{mode:'fill',uniforms:{cutoff:j===1?1:0},images:{src:frame[j-1].target}})
  }
  bind(-1)
  let [src,,soft,blur,glow,shimmer]=frame.map(f=>f.target)
  draw('end',{mode:'fill',images:{src,soft,blur,glow,shimmer},uniforms:{amount,spot,mask}})
 }
 return {begin,body,sun,flare,finish,draw}
}
