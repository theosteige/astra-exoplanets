// Original score with a separate filtered air layer, controlled by the speed of the flight.
// Nothing is loaded into the audio context or played before a user gesture.
let audio=null
const soundtrack='@SCORE@'
function scores(){
 const element=new Audio(soundtrack)
 element.loop=true;element.preload='auto'
 let active=false,visible=!document.hidden,held=!!hold
 let ac,master,sweep,filter,pan
 try{
  ac=new (window.AudioContext||window.webkitAudioContext)()
  master=ac.createGain();master.gain.value=0;master.connect(ac.destination)
  let music=ac.createGain();music.gain.value=.59;music.connect(master)
  ac.createMediaElementSource(element).connect(music)
  const buffer=ac.createBuffer(2,ac.sampleRate*4,ac.sampleRate),source=ac.createBufferSource(),rand=seedRand(155)
  for(let n=0;n<2;n++){
   let x=buffer.getChannelData(n),z=0
   for(let k=0;k<x.length;k++){
    z=.98*z+.02*(rand()*2-1)
    x[k]=(z+.045*(rand()*2-1))*Math.min(1,k/480,(x.length-k)/480)
   }
  }
  source.buffer=buffer;source.loop=true
  filter=ac.createBiquadFilter();filter.type='lowpass';filter.frequency.value=220;filter.Q.value=.61
  sweep=ac.createGain();sweep.gain.value=0
  pan=ac.createStereoPanner()
  source.connect(filter);filter.connect(sweep);sweep.connect(pan);pan.connect(master);source.start()
 }catch{ac=null;element.volume=.59}
 function reflect(){
  $('sound').setAttribute('aria-label',active?'Mute sound':'Enable sound')
  $('sound').setAttribute('aria-pressed',String(active))
 }
 function respond(){
  reflect()
  if(active&&visible&&!held){
   if(ac){ac.resume();master.gain.setTargetAtTime(.93,ac.currentTime,.22)}
   element.play().catch(err=>{
    if(err.name==='AbortError')return
    active=false;reflect()
    if(ac)ac.suspend()
    console.warn('Sound unavailable',err.name)
   })
  }else{
   element.pause();if(ac){master.gain.value=0;ac.suspend()}
  }
 }
 let next=0
 return {
  toggle(){
   active=!active
   if(active&&(auto||hold?.auto))element.currentTime=filmTime
   respond()
  },
  cue(t){if(active&&Math.abs(element.currentTime-t)>1.8)element.currentTime=t},
  visibility(value){if(value!==visible){visible=value;respond()}},
  hold(v){held=v;respond()},
  set(p,s,mode,ph,alt){
   if(!active||!visible||held)return
   if(auto&&Math.abs(element.currentTime-filmTime)>1.5&&element.readyState>=3&&!element.seeking)element.currentTime=filmTime
   if(!ac||ac.currentTime<next)return
   next=ac.currentTime+.072
   let wind=clamp(1.7*s+.52*ease(.4,.63,p)*ease(.86,.648,p)+.13*alt,0,.82)
   let pass=mode===1?Math.max(0,sin(ph))**6:0
   sweep.gain.setTargetAtTime(.39*wind+.105*pass,ac.currentTime,.16)
   filter.frequency.setTargetAtTime(156+510*wind+200*pass,ac.currentTime,.17)
   pan.pan.setTargetAtTime(.29*sin(p*22.71)+pass*.243,ac.currentTime,.19)
  }
 }
}
function toggleAudio(){
 if(!audio)audio=scores()
 audio.toggle()
}
