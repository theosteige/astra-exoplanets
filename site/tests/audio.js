// Check format support and metadata without requesting autoplay or audible output.
{
 const track=document.createElement('audio')
 track.preload='metadata'
 console.log('AAC',track.canPlayType('audio/mp4; codecs="mp4a.40.2"'))
 track.onloadedmetadata=()=>console.log('SCORE',track.duration,track.muted?'muted':'ready')
 track.onerror=()=>console.log('AUDIO ERROR',track.error?.message||track.error?.code)
 track.src=soundtrack
 // An inert transport tests gesture logic, never connecting to an output device.
 const NativeAudio=window.Audio,NativeAC=window.AudioContext
 const transport={currentTime:0,playing:false,pause(){this.playing=false},play(){this.playing=true;return Promise.resolve()}}
 try{
  window.Audio=function(){return transport}
  window.AudioContext=function(){throw Error('exercise the HTML audio route')}
  const check=(ok,m)=>{if(!ok)throw Error('audio test '+m)}
  $('sound').click()
  check(transport.playing&&$('sound').getAttribute('aria-pressed')==='true','play')
  $('auto').click();$('auto').click();check(!transport.playing,'hold')
  $('auto').click();check(transport.playing,'resume')
  audio.visibility(false);check(!transport.playing,'offscreen')
  audio.visibility(true);check(transport.playing,'back onscreen')
  $('sound').click();check(!transport.playing&&$('sound').getAttribute('aria-pressed')==='false','mute')
  console.log('TRANSPORT PASSED')
 }finally{
  window.Audio=NativeAudio;window.AudioContext=NativeAC
 }
}
