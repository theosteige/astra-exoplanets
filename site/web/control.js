const box=$('flight'),screenCanvas=$('cosmos'),hud=$('hud')
const coarse=matchMedia('(pointer: coarse)'),reduced=matchMedia('(prefers-reduced-motion: reduce)')
const state=initialState()
const tickPos=[.106,.168,.337,.436,.692,.835]
const filmKeys=[[0,0],[3,.019],[9.2,.108],[14.3,.168],[19,.263],[24.1,.337],[29.4,.435],[35.1,.55],[40,.696],[46.8,.827],[51,.891],[57,.966],[61.8,1]]
const filmLength=filmKeys.at(-1)[0]
const forwardTime=p=>{
 let lo=0,hi=filmLength
 for(let j=0;j<20;j++){let m=(lo+hi)*.5;if(frameAt(m,filmKeys)[0]<p)lo=m;else hi=m}
 return (lo+hi)*.5
}
const playPath='<svg viewBox="0 0 24 24"><path fill="currentColor" d="M7 4v16l13-8Z"/></svg>'
const pausePath='<svg viewBox="0 0 24 24"><path stroke-width="3.45" d="M8 5v14M16 5v14"/></svg>'
let gfx,layout,panel=0,W,H,ready=false,lost=false,atWorld=false,hidden=false,paused=reduced.matches
let destination=0,auto=false,filmTime=0,returnFrom=0,returnAt=0,returnDuration=0,lastFrame=0,lastMove=0,focusAt=0,spinV=[0,0]
let aimZoom=0,aimSystem=0,aimSpin=[0,0],aimTilt=state.tilt,aimRoll=0,modeFrom=[1,0,0,0],modeAt=-60
let loadedAt=0,zoomLocked=0,ratio=1,limitRatio=1,gpuTime=16.66,qualityAt=0,frames=0,stamp=0,frameHandle=0,speed=1
const scaleTime=[.35,1,4]
let speedId=1,interacting=false,interactiveStart=0,lastChart=-99,chartW=0,chartH=0
const clock=()=>performance.now()*.001
const easeIn=(old,target,lam,dt)=>mix(old,target,1-Math.exp(-lam*dt))
const setText=(el,v)=>{if(el.textContent!==v)el.textContent=v}
const pointerState=new Map()
let drag=null,rollZoom=null,diveTween=null,diveOrigin=null
let hold=null,lastAction=0,visible=true,frozenAt=0,hoverAt=-10
function notice(){
 lastAction=clock()
 box.classList.remove('cruise')
}
function overrideDive(){
 if(diveTween){aimSpin=state.spin.slice();aimZoom=state.zoom;diveTween=null}
}
function flyTo(x,y){
 halt()
 spinV=[0,0]
 const here=state.spin.slice(),out=state.zoom>.58||aimZoom>.58
 if(!out)diveOrigin=here
 const end=out?diveOrigin||here:findLanding(state,W/H,[(x-W*.5)/H,.5-y/H],layout)
 diveTween={start:clock(),from:here,to:end,z0:state.zoom,z1:out?0:1.32,duration:reduced.matches?0:out?1.78:2.66}
 if(out)diveOrigin=null
 focusAt=-60;wake()
}
const readyMode=()=>atWorld&&!returnDuration
const isUp=i=>state.weights[i]>.985
const setHide=v=>{
 hidden=v
 hud.classList.toggle('quiet',v);hud.inert=v;$('reveal').hidden=!v
 if(v)screenCanvas.focus({preventScroll:true})
}
const playIcon=(el,playing,what='')=>{
 const label=(playing?'Pause':'Play')+what
 if(el.getAttribute('aria-label')!==label||!el.firstChild){el.setAttribute('aria-label',label);el.innerHTML=playing?pausePath:playPath}
}
function syncPlay(){
 playIcon($('auto'),auto||!!returnDuration,' flight')
 playIcon($('motion'),!paused)
}
function halt(){
 if(hold){
  modeAt+=clock()-hold.at
  hold=null;paused=reduced.matches
  audio?.hold(false)
 }
 auto=false;returnDuration=0
 overrideDive()
 hideTag()
 syncPlay()
}
function pauseAction(){
 if(hold){
  const delta=clock()-hold.at
  modeAt+=delta;returnAt+=delta
  auto=hold.auto;returnDuration=hold.duration;paused=hold.paused
  if(returnDuration)destination=0
  hold=null;audio?.hold(false)
 }else if(auto||returnDuration){
  hold={auto,at:clock(),duration:returnDuration,paused}
  paused=true;auto=false;returnDuration=0;destination=state.p
  audio?.hold(true)
 }else if(readyMode()){
  halt();paused=!paused
 }else startAuto()
 syncPlay();wake()
}
function startAuto(){
 halt();filmTime=forwardTime(state.p);audio?.cue(filmTime);auto=true;paused=false;lastAction=clock();syncPlay();wake()
}
function back(){
 halt()
 if(state.p<.0001)return
 setPanel(0);setZoom(0);aimSpin=[0,0];aimRoll=aimSystem=0;aimTilt=.453;spinV=[0,0]
 returnFrom=state.p;returnAt=clock();returnDuration=reduced.matches?0:1.24+6.3*state.p
 destination=0;if(!returnDuration)state.p=0
 syncPlay();wake()
}
function setPanel(n){
 if(n!==panel){
  overrideDive();diveOrigin=null;hideTag()
  modeAt=clock();modeFrom=state.weights.slice()
  if(n===1&&!auto){aimTilt=.453;aimRoll=0}
  panel=n
  aimZoom=aimSystem=0
  aimSpin=[0,0];spinV=[0,0]
  if(n===2)state.cross=-2.24
  refreshMode()
 }
 focusAt=clock()
 wake()
}
function choose(n){
 halt()
 if(n===0&&panel===0){aimSpin=[0,0];setZoom(0);spinV=[0,0]}
 if(n===1&&panel===1){aimRoll=0;aimTilt=.453;aimSystem=0}
 setPanel(n)
}
function updatePanel(now){
 const dt=(now-modeAt)/(reduced.matches?.001:1.56)
 const a=smooth(dt)
 for(let j=0;j<4;j++)state.weights[j]=mix(modeFrom[j],j===panel?1:0,a)
}
function refreshMode(){
 Array.from($('tabs').children).forEach((b,i)=>b.setAttribute('aria-pressed',i===panel))
 setText($('rate'),speed+'×')
 const description='Playback speed · '+speed+(speed===1?' Earth day':' Earth days')+' per second'
 $('rate').title=description;$('rate').setAttribute('aria-label',description)
 syncPlay()
}
function setZoom(n){aimZoom=clamp(n,-.58,1.46)}
function manualP(n,instant=false){
 halt();destination=clamp(n)
 if(destination>.994)destination=1
 if(destination<.0002)destination=0
 if(instant||reduced.matches)state.p=destination
 wake()
}
function update(dt,now){
 if(hold)return
 const old=state.p
 if(auto){
  filmTime+=dt
  if(filmTime<=filmLength){state.p=destination=frameAt(filmTime,filmKeys)[0]}
  else{
   destination=state.p=1
   const s=filmTime-filmLength
   // A hands-free tour that gives way immediately to any touch or scroll.
   if(s<17.){
    aimZoom=s<4.2?.095*ease(.1,4.2,s):(.095+1.265*ease(4.2,8.73,s))*ease(14.4,10.42,s)
    const polar=ease(11.82,15.67,s)
    aimSpin=[-1.329*polar,.866*polar]
   }else if(s<32.8){
    if(panel!==1){setPanel(1);state.phase=.35;speedId=1;speed=1;refreshMode()}
    const polar=ease(19.8,17.,s)
    aimSpin=[-1.329*polar,.866*polar]
    aimTilt=.425+.31*ease(17,24,s)-.68*ease(24,32.8,s)
    aimRoll=.084*sin((s-17)*.32)
   }
   else if(s<46.){if(panel!==2)setPanel(2)}
   else if(s<52.6){if(panel!==3)setPanel(3)}
   else{if(panel!==0)setPanel(0);if(s>55.5){halt();focusAt=now}}
  }
 }else if(returnDuration){
  const u=clamp((now-returnAt)/returnDuration)
  state.p=returnFrom*(1.-smooth(u))
  if(u===1)halt()
 }else{
  const k=1.-Math.exp(-8.9*dt),gap=destination-state.p
  state.p+=clamp(gap*k,-.184*dt,.184*dt)
  if(Math.abs(destination-state.p)<.00024)state.p=destination
 }
 state.speed=easeIn(state.speed,clamp((state.p-old)/Math.max(.001,dt),-.42,.42),9.,dt)
 if(state.p===1&&!atWorld){
  atWorld=true;interactiveStart=focusAt=now;zoomLocked=now+.7
  refreshMode()
 }else if(state.p<.9994&&atWorld){
  atWorld=false;setPanel(0);aimZoom=0;aimSpin=[0,0];spinV=[0,0];diveOrigin=null
 }
 updatePanel(now)
 if(!drag&&!reduced.matches){
  for(let j=0;j<2;j++){aimSpin[j]+=spinV[j]*dt;spinV[j]*=Math.exp(-4.1*dt)}
 }
 if(!paused){
  state.time+=dt;state.drift+=dt
  if(atWorld){
   state.axial+=.028*dt*(1.-state.weights[2])
   if(panel===1){
    state.phase=(state.phase+dt*tau/CONSTANTS.period*speed)%tau
    state.orbitClock+=dt*.52*speed
   }
   if(panel===2&&!interacting&&now-modeAt>=1.27){state.cross+=dt*.37;if(state.cross>2.26)state.cross=-2.26}
  }
 }
 if(diveTween){
  let tr=diveTween,k=tr.duration?clamp((now-tr.start)/tr.duration):1
  aimZoom=state.zoom=mix(tr.z0,tr.z1,smooth(k))
  aimSpin=lerpList(tr.from,tr.to,ease(0,.85,k));state.spin=aimSpin.slice()
  if(k===1)diveTween=null
 }
 aimSpin[1]=clamp(aimSpin[1],-1.21,1.21)
 state.zoom=easeIn(state.zoom,aimZoom,6.1,dt)
 state.orbitZoom=easeIn(state.orbitZoom,aimSystem,9,dt)
 state.roll=easeIn(state.roll,aimRoll,10,dt)
 state.tilt=easeIn(state.tilt,aimTilt,10,dt)
 for(let j=0;j<2;j++){
  state.spin[j]=easeIn(state.spin[j],aimSpin[j],14,dt)
  state.pan[j]=easeIn(state.pan[j],reduced.matches?0:look[j],4.8,dt)
 }
 if(!auto&&Math.abs(state.speed)<.00003)state.speed=0.
}
function resize(force=false){
 const w=box.clientWidth
 let h=test?test[1]:(embedded||self!==top)&&!document.fullscreenElement?Math.min(820,Math.max(615,Math.round(w*.88))):innerHeight
 h=Math.max(284,Math.round(h))
 if(!force&&w===W&&h===H)return
 box.style.setProperty('--H',h+'px')
 box.style.setProperty('--curve',clamp(.146*h,48,106)+'px')
 W=w;H=h;state.viewportH=h
 box.dataset.short=h<476?'true':'false'
 limitRatio=Math.min(test?1:devicePixelRatio||1,2.5,Math.sqrt(8.4e6/(w*h)),4096/Math.max(w,h))
 ratio=limitRatio;qualityAt=clock();chartW=0
 if(gfx)gfx.resize(Math.round(W*ratio),Math.round(H*ratio))
 wake()
}
function adapt(now,ms){
 if(test||frames<8||document.hidden||ms>1100)return
 gpuTime=mix(gpuTime,Math.min(ms,120),ms>44?.115:.044)
 if(now-qualityAt<(gpuTime>47?.9:3.))return
 let next=ratio
 const low=Math.min(limitRatio,gpuTime>45?.63:.78)
 if(gpuTime>27&&ratio>low+.08)next=Math.max(low,ratio*.82)
 if(gpuTime<17.65&&ratio<limitRatio-.08)next=Math.min(limitRatio,ratio*1.15)
 if(next!==ratio){
  ratio=next;qualityAt=now;gpuTime=19
  gfx.resize(Math.round(W*ratio),Math.round(H*ratio))
 }
}
function drawTrace(){
 let graph=$('curve'),w=graph.clientWidth,h=graph.clientHeight
 if(!w||!h)return
 if(lastChart===state.cross&&w===chartW&&h===chartH)return
 let g=graph.getContext('2d'),d=Math.min(2,devicePixelRatio||1)
 if(w!==chartW||h!==chartH){
  graph.width=w*d;graph.height=h*d;g.setTransform(d,0,0,d,0,0)
  chartW=w;chartH=h
 }
 lastChart=state.cross;g.clearRect(0,0,w,h)
 const xy=(hour,ppm)=>[w*(.5+hour/4.7),h*(.245-ppm/2480)]
 const dot=(x,y,r,c)=>{g.fillStyle=c;g.beginPath();g.arc(x,y,r,0,tau);g.fill()}
 g.strokeStyle='#8297ad69';g.lineWidth=1
 g.beginPath();g.moveTo(0,h*.245);g.lineTo(w,h*.245);g.stroke()
 for(let [x,y] of observations.samples)dot(...xy(x,y),2.65,'#8bdcff')
 g.beginPath();g.lineWidth=1.5;g.strokeStyle='#ffdfa4'
 for(let p of observations.model)g.lineTo(...xy(...p))
 g.stroke()
 let f=transitAt(state.cross)[0]
 const [x,y]=xy(state.cross,f)
 g.strokeStyle='#f3f6fa92';g.lineWidth=1
 g.beginPath();g.moveTo(x,0);g.lineTo(x,h);g.stroke()
 dot(x,y,4.3,'#fff6e2')
 setText($('loss'),(f<-.5?'−':'')+(Math.abs(f)/10000).toFixed(3)+'%')
 $('transitScrub').value=1000*(.5+state.cross/4.52)
 $('transitScrub').setAttribute('aria-valuetext',state.cross.toFixed(2)+' hours from mid-transit')
}
function worldXY(a){return [W*.5+a[0]*H,H*(.5-a[1])]}
function place(id,x,y){
 const el=$(id);el.style.left=x.toFixed(2)+'px';el.style.top=y.toFixed(2)+'px'
}
function drawUI(now){
 const p=state.p
 const cruise=!!(auto||returnDuration)&&!hidden&&now-lastAction>3.25
 box.classList.toggle('cruise',cruise)
 if(cruise||(!paused&&now-hoverAt>1.63))hideTag()
 const site= p<.135?'Earth':p<.21?'Moon':p<.289?'Inner Solar System':p<.387?'Saturn':p<.469?'Solar System':p<.723?Math.round(CONSTANTS.lightYears*ease(.469,.723,p))+' light-years':'TOI-2215'
 setText($('where'),site)
 let caption=''
 if(p>=.723)caption=atWorld?['Candidate · Artist’s view','Candidate · Sizes enlarged','Candidate · Transit model','Candidate · Relative sizes'][panel]:'231 light-years away'
 else if(p>.469)caption='from Earth'
 setText($('caption'),caption)
 if(site==='1 light-years')setText($('where'),'1 light-year')
 const home=p<.0045&&!auto&&!returnDuration
 $('instruction').hidden=!home
 $('rail').hidden=home
 $('flytools').hidden=atWorld
 $('photo').hidden=!atWorld||embedded
 $('explore').hidden=!atWorld
 $('progress').value=p*10000
 $('progress').setAttribute('aria-valuetext',site)
 $('fill').style.width=(100*p)+'%'
 $('orbitTime').hidden=!atWorld||!isUp(1)
 $('crossing').hidden=!atWorld||!isUp(2)
 $('earthTag').hidden=$('bodyTag').hidden=!atWorld||!isUp(3)
 setText($('directLabel'),p>.782?'Explore':'TOI-2215')
 if(atWorld){
  if(isUp(1)){
   $('orbitScrub').value=clamp(state.phase/tau)*1000
   $('orbitScrub').setAttribute('aria-valuetext',(clamp(state.phase/tau)*CONSTANTS.period).toFixed(2)+' days')
  }
  if(isUp(2))drawTrace()
  if(isUp(3)){
   let a=layout.earth2,b=layout.target
   const portrait=layout.portrait
   let py=portrait?worldXY(b)[1]+b[2]*H+10:worldXY(b)[1]+b[2]*H+Math.min(20,H*.023)
   place('bodyTag',worldXY(b)[0],py)
   place('earthTag',worldXY(a)[0],portrait?worldXY(a)[1]+a[2]*H+10:py)
  }
  let h=(isUp(0)&&!auto&&now-focusAt<4.4&&focusAt>0&&!interacting&&state.zoom<.24)
  $('hint').style.opacity=h?'1':'0'
  if(h)setText($('hint'),coarse.matches?'Drag to turn · Tap to dive':'Drag to turn · Click to dive')
 }else $('hint').style.opacity=0
}
const look=[0,0]
function draw(now){
 layout=renderScene(state,W/H)
 drawUI(now)
}
function animate(ms){
 frameHandle=0
 if(!ready||lost||!visible||document.hidden||test)return
 let now=clock(),elapsed=ms-lastFrame
 lastFrame=ms
 if(elapsed>0&&elapsed<12.7){lastFrame-=elapsed;wake();return}
 let dt=clamp(elapsed*.001,.001,.25)
 frames++;adapt(now,elapsed)
 update(dt,now)
 draw(now)
 if(audio)audio.set(state.p,Math.abs(state.speed),panel,state.phase,state.zoom)
 let changing=!hold&&(auto||returnDuration||diveTween||state.p!==destination||!paused||!hidden&&(atWorld&&now-focusAt<5.5)||now-lastMove<2||now-modeAt<2.25||Math.abs(state.zoom-aimZoom)>.001||Math.abs(state.speed)>.0001)
 if(changing)wake()
}
function wake(){if(!test&&ready&&visible&&!frameHandle&&!lost&&!document.hidden)frameHandle=requestAnimationFrame(animate)}
function setVisibility(){
 const suspended=document.hidden||!visible
 if(suspended&&!frozenAt){
  frozenAt=clock()
  if(frameHandle)cancelAnimationFrame(frameHandle)
  frameHandle=0
 }else if(!suspended&&frozenAt){
  const skip=clock()-frozenAt
  if(!hold){modeAt+=skip;returnAt+=skip}
  if(diveTween)diveTween.start+=skip
  lastAction+=skip;focusAt+=skip
  lastFrame=performance.now();frozenAt=0;wake()
 }
 audio?.visibility(!suspended)
}
function hideTag(){if(!$('tag').hidden){$('tag').hidden=true;screenCanvas.style.cursor=''}}
function pick(x,y){
 if(!layout||!atWorld||!isUp(panel))return
 const near=(dst,min=21)=>distance([x,y],worldXY(dst))<Math.max(min,dst[2]*H)
 if(panel===2){
  if(near(layout.transitStar))return ['Set time',()=>placeInTransit(x)]
  return
 }
 if(panel===3&&near(layout.earth2))return ['Earth',back]
 if(panel===1&&layout.off[2]<0&&near(layout.star))return ['Transit',()=>choose(2)]
 if(near(layout.target)){
  if(panel!==0)return ['Planet',()=>choose(0)]
  return [aimZoom>.58?'Pull back':'Dive closer',()=>flyTo(x,y)]
 }
 if(panel!==3&&layout.starVis>.3&&near(layout.star))return ['Transit',()=>choose(2)]
 if(panel===0&&state.zoom>.25)return ['Pull back',()=>flyTo(x,y)]
 if(panel===1&&phaseAtPoint(x,y).pixels<(coarse.matches?25:14))return ['Move here',()=>placeInOrbit(x,y)]
}
function scroll(delta){
 if(!ready)return
 const now=clock()
 lastMove=now;hideTag();notice()
 if(atWorld&&now<zoomLocked&&delta>0)return
 if(atWorld&&panel===1){
  halt();aimSystem=clamp(aimSystem+delta*.00084,-.55,.53);wake();return
 }
 if(atWorld&&panel===2){
  halt();state.cross=clamp(state.cross+delta*.0026,-2.26,2.26);paused=true;syncPlay();wake();return
 }
 if(atWorld&&panel===3&&delta>0){choose(0);return}
 if(atWorld&&(delta>0||aimZoom>.003)){
  halt();focusAt=0;setZoom(Math.max(0,aimZoom+delta*.00134));wake();return
 }
 if(atWorld&&panel!==0){choose(0);return}
 if(auto||returnDuration)destination=state.p
 manualP(destination+delta/4580)
}
function eventPoint(e){
 const rect=screenCanvas.getBoundingClientRect()
 return [e.clientX-rect.left,e.clientY-rect.top]
}
function input(){
 for(const name of ['pointermove','pointerdown','focusin','keydown'])box.addEventListener(name,notice,{passive:true})
 for(let mark of tickPos){
  let i=document.createElement('i');i.style.left=(mark*100)+'%';$('bar').append(i)
 }
 if(coarse.matches)setText($('instruction').querySelector('span'),'Swipe up to fly')
 $('origin').onclick=()=>{
  if(state.p>.004||destination>0)back()
  else{aimSpin=[0,0];spinV=[0,0];wake()}
 }
 $('home').onclick=back
 $('motion').onclick=$('auto').onclick=pauseAction
 $('arrive').onclick=()=>manualP(1)
 $('instruction').onclick=startAuto
 $('progress').oninput=e=>manualP(+e.target.value/10000,true)
 $('hide').onclick=()=>setHide(true)
 $('reveal').onclick=()=>setHide(false)
 for(let [i,b] of Array.from($('tabs').children).entries())b.onclick=()=>choose(i)
 $('orbitScrub').oninput=e=>{
  halt();paused=true;syncPlay();state.phase=e.target.value/1000*tau;lastMove=clock();wake()
 }
 $('transitScrub').oninput=e=>{
  halt();paused=true;syncPlay();state.cross=(e.target.value/1000-.5)*4.52;lastMove=clock();wake()
 }
 $('rate').onclick=()=>{
  halt();paused=false;speedId=(speedId+1)%scaleTime.length;speed=scaleTime[speedId];refreshMode();wake()
 }
 $('sound').onclick=toggleAudio
 $('photo').onclick=capture
 $('fullscreen').hidden=!document.fullscreenEnabled
 $('fullscreen').onclick=async()=>{
  try{
   if(document.fullscreenElement)await document.exitFullscreen()
   else await box.requestFullscreen()
  }catch(e){$('fullscreen').hidden=true}
 }
 document.addEventListener('fullscreenchange',()=>{
  const on=!!document.fullscreenElement
  $('fullscreen').setAttribute('aria-label',on?'Exit fullscreen':'Enter fullscreen')
  $('fullscreen').querySelector('path').setAttribute('d',on?'M3 9h6V3m6 0v6h6M3 15h6v6m6 0v-6h6':'M9 4H4v5M15 4h5v5M4 15v5h5m11-5v5h-5')
  resize(true)
 })
 box.addEventListener('wheel',e=>{
  if(e.ctrlKey&&!atWorld)return
  let d=e.deltaY*(e.deltaMode===1?22:e.deltaMode===2?485:1)
  if(e.ctrlKey)d*=-7
  if(!d)return
  if(self!==top&&!document.fullscreenElement&&((state.p===0&&d<0)||(atWorld&&panel===0&&aimZoom>=1.46&&d>0)))return
  e.preventDefault();scroll(clamp(d,-463,463))
 },{passive:false})
 screenCanvas.addEventListener('pointerdown',e=>{
  if(!ready||e.button!==0)return
  lastMove=clock();focusAt=0;hideTag()
  if(e.isTrusted)screenCanvas.setPointerCapture(e.pointerId)
  let [x,y]=eventPoint(e)
  pointerState.set(e.pointerId,[x,y])
  if(pointerState.size===2){
   rollZoom={start:distance(...pointerState.values()),value:panel===1?aimSystem:aimZoom,p:destination}
   if(drag)drag.moved=true
   halt()
   return
  }
  if(pointerState.size>2)return
  let hit=pick(x,y)
  const onOrbit=atWorld&&panel===1&&isUp(1)&&hit&&hit[0]!=='Transit'
  const onStar=atWorld&&panel===2&&isUp(2)&&hit
  drag={x,y,start:[x,y],moved:false,t:lastMove,mode:'',button:hit,onOrbit,onStar}
  spinV=[0,0]
 })
 screenCanvas.addEventListener('pointermove',e=>{
  if(!ready)return
  const [x,y]=eventPoint(e)
  if(!drag||!pointerState.has(e.pointerId)){
   if(e.pointerType==='mouse'){
    look[0]=x/W-.5;look[1]=.5-y/H
    const hit=pick(x,y)
    if(hit&&!hidden&&!drag){
     hoverAt=clock();screenCanvas.style.cursor='pointer'
     $('tag').hidden=false;setText($('tag'),hit[0]);place('tag',Math.min(x+15,W-115),Math.max(8,y-38))
    }else hideTag()
    if(!paused){lastMove=clock();wake()}
   }
   return
  }
  pointerState.set(e.pointerId,[x,y])
  lastMove=clock()
  if(rollZoom&&pointerState.size>1){
   let k=Math.log(Math.max(1,distance(...pointerState.values()))/Math.max(1,rollZoom.start))
   if(!atWorld)manualP(rollZoom.p-k*.225)
   else if(panel===1)aimSystem=clamp(rollZoom.value+k,-.55,.53)
   else if(panel===0)setZoom(rollZoom.value+k)
   wake();return
  }
  if(!drag.moved&&distance([x,y],drag.start)>4){
   let vertical=Math.abs(y-drag.start[1])>Math.abs(x-drag.start[0])
   drag.moved=true;interacting=true
   if(auto||returnDuration)destination=state.p
   halt()
   drag.mode=drag.onOrbit?'phase':drag.onStar?'trace':atWorld?(panel===1?'orbit':panel===2?'time':'look'):(vertical?'fly':'look')
  }
  if(!drag.moved)return
  let dx=x-drag.x,dy=y-drag.y
  const dt=Math.max(.009,lastMove-drag.t)
  let scale=3.46/Math.min(W,H)
  if(drag.mode==='fly'){
   manualP(destination-dy/H*.277)
  }else if(drag.mode==='phase'){
   placeInOrbit(x,y)
  }else if(drag.mode==='trace'){
   placeInTransit(x)
  }else if(drag.mode==='orbit'){
   aimRoll+=dx*scale*.68;aimTilt=clamp(aimTilt-dy*scale,.095,1.52)
  }else if(drag.mode==='time'){
   paused=true;syncPlay();state.cross=clamp(state.cross+dx*4.52/Math.min(W,H*.76),-2.26,2.26)
  }else{
   scale*=Math.exp(-.65*state.zoom)
   let diff=[-dx*scale,dy*scale]
   for(let i=0;i<2;i++){
    aimSpin[i]+=diff[i]
    spinV[i]=clamp(.51*spinV[i]+.49*diff[i]/dt,-2.6,2.6)
   }
  }
  drag.x=x;drag.y=y;drag.t=lastMove;wake()
 })
 function release(e){
  if(!pointerState.has(e.pointerId))return
  pointerState.delete(e.pointerId);rollZoom=null
  if(pointerState.size){
   let pt=pointerState.values().next().value
   drag.x=pt[0];drag.y=pt[1];drag.moved=true;drag.mode=atWorld?(panel===1?'orbit':panel===2?'time':'look'):'fly'
   return
  }
  if(drag){
   if(clock()-drag.t>.06)spinV=[0,0]
   if(!drag.moved&&e.type==='pointerup'){
    if(hidden)setHide(false)
    else if(drag.button)drag.button[1]()
    else if(!atWorld||auto||hold)pauseAction()
   }
  }
  drag=null;interacting=false;lastMove=clock();wake()
 }
 for(let name of ['pointerup','pointercancel','lostpointercapture'])screenCanvas.addEventListener(name,release)
 screenCanvas.addEventListener('pointerleave',()=>{
  hideTag();look[0]=look[1]=0
 })
 document.addEventListener('keydown',e=>{
  if(e.metaKey||e.altKey||e.ctrlKey||!ready)return
  notice()
  if(e.target.tagName==='INPUT'&&e.key.startsWith('Arrow'))return
  if(e.target.tagName==='BUTTON'&&(e.key==='Enter'||(e.key===' '&&e.target.matches(':focus-visible'))))return
  const key=e.key.toLowerCase()
  if(key===' '||key==='k')pauseAction()
  else if(key==='h')setHide(!hidden)
  else if(key==='m')toggleAudio()
  else if(key==='p'&&!embedded)capture()
  else if(key==='f'&&!$('fullscreen').hidden)$('fullscreen').click()
  else if(key==='home')back()
  else if(key==='end')manualP(1)
  else if(['arrowleft','arrowright'].includes(key)){
   let dir=key==='arrowleft'?-1:1
   if(!atWorld)manualP(destination+dir*.081)
   else choose((4+panel+dir)%4)
  }else if(['arrowdown','arrowup','+','-','='].includes(key))scroll(['arrowup','-'].includes(key)?-252:252)
  else if(['1','2','3','4'].includes(key)&&atWorld)choose(Number(key)-1)
  else if(key==='escape'){if(hidden)setHide(false);else if(atWorld)choose(0);else halt()}
  else return
  e.preventDefault();lastMove=clock();wake()
 })
}
const imageOrder=['earth','lights','cloud','sky','galaxy','normal','specular','moon','saturn','ring','azure','plasma','density']
async function sharpen(renderer,big){
 if(!upgrades.assets||navigator.connection?.saveData||/2g/.test(navigator.connection?.effectiveType||''))return
 const sources=big<=4096?upgrades.mobile:upgrades.assets
 for(const key of imageOrder){
  if(!sources[key])continue
  if(renderer!==gfx||lost)return
  // Stagger the uploads so the largest maps never decode simultaneously.
  await new Promise(resolve=>requestAnimationFrame(resolve))
  if(renderer!==gfx||lost)return
  try{await renderer.load(key,big,sources[key]);wake()}
  catch(e){console.warn('Keeping compact texture for '+key)}
 }
}
async function prepare(){
 resize(true)
 gfx=raster(screenCanvas)
 resize(true)
 const lean=coarse.matches||navigator.deviceMemory<=4
 const big=lean?4096:8192,queue=imageOrder.slice()
 async function next(){
  while(queue.length&&!lost){
   const key=queue.shift()
   try{await gfx.load(key,big)}
   catch(error){
    if(!upgrades.mobile)throw error
    const backup=upgrades.mobile[key]||upgrades.assets[key]
    if(!backup)throw error
    await gfx.load(key,Math.min(4096,big),backup)
   }
  }
 }
 await Promise.all(Array.from({length:lean?2:upgrades.assets?6:3},next))
 if(lost)return
 ready=true;lost=false;loadedAt=clock();lastFrame=performance.now();refreshMode()
 if(test){
  Object.assign(state,typeof test[0]==='number'?{p:test[0]}:test[0])
  destination=state.p;atWorld=state.p===1;panel=state.weights.indexOf(Math.max(...state.weights));refreshMode()
 }
 draw(clock())
 box.dataset.ready='true';$('loading').style.opacity='0'
 $('loading').setAttribute('aria-label','Ready')
 if(!test)sharpen(gfx,big)
 if(test){document.getAnimations().forEach(a=>{if(a.constructor.name!=='CSSAnimation')a.finish()});console.log('FRAME',gfx.gl.getError());@CHECK@}
 wake()
}
function fail(e){
 ready=false
 box.dataset.ready='false';hud.inert=true
 let loading=$('loading');loading.classList.add('fallback')
 loading.querySelector('.spark').hidden=true
 loading.style.opacity='1'
 function explain(){
  $('notice').textContent='This flight needs WebGL 2. Try a browser with graphics acceleration enabled.'
  loading.setAttribute('aria-label',$('notice').textContent)
 }
 if(movie&&!box.querySelector('video')){
  const video=document.createElement('video')
  video.controls=true;video.playsInline=true;video.preload='metadata'
  video.setAttribute('aria-label','Earth to TOI-2215 · film')
  video.poster=loading.querySelector('img').currentSrc
  video.onerror=()=>{video.remove();explain()}
  video.src=movie;box.appendChild(video)
 }else explain()
 console.error(e.stack||e)
}
function boot(){
box.dataset.ready='false'
input()
screenCanvas.addEventListener('webglcontextlost',e=>{e.preventDefault();lost=true;ready=false;box.dataset.ready='false';$('loading').style.opacity='1'})
screenCanvas.addEventListener('webglcontextrestored',()=>{lost=false;gfx=null;prepare().catch(fail)})
window.addEventListener('resize',()=>resize())
document.addEventListener('visibilitychange',setVisibility)
if(!test&&'IntersectionObserver' in window){
 const watcher=new IntersectionObserver(entries=>{
  visible=entries.at(-1).isIntersecting
  setVisibility()
 })
 watcher.observe(box)
}
prepare().catch(fail)
}
