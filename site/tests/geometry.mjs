import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {runInNewContext} from 'node:vm'
const web=new URL('../web/',import.meta.url)
const env={observations:JSON.parse(readFileSync(new URL('transit.json',web),'utf8'))}
const files=['engine','pipeline','journey','targeting']
runInNewContext(files.map(name=>readFileSync(new URL(name+'.js',web),'utf8')).join('\n')+
  '\nglobalThis.check={CONSTANTS,camera,initialState,transitAt,frameAt,silhouettePosition,findLanding,transform,rayOnGlobe,track,makeStars}',env)
const {CONSTANTS:C,camera,initialState,transitAt,frameAt,findLanding,transform,rayOnGlobe,track,makeStars}=env.check
const close=(actual,want,epsilon=1e-6)=>assert.ok(Math.abs(actual-want)<epsilon,actual+' expected '+want)
const allFinite=x=>typeof x==='number'?Number.isFinite(x):typeof x==='object'?Object.values(x).every(allFinite):true
const setups=[[256,328],[320,566],[360,756],[375,812],[390,844],[412,868],[516,614],[728,641],[768,1024],[802,376],[914,412],[812,305],[1000,1015],[1024,704],[1280,720],[1460,894],[1920,1080],[2880,1800],[3440,1440],[3840,2160]]
let views=0,landings=0,phases=0
for(const [width,height] of setups){
 const A=width/height
 const state=()=>({...initialState(),viewportH:height})
 for(let j=0;j<=512;j++){
  const st={...state(),p:j/512,time:j/4,drift:j/4,pan:[Math.sin(j*.04)*.42,Math.cos(j*.01)*.36]}
  const cam=camera(st,A)
  assert.ok(allFinite(cam))
  for(const layer of ['star','earth','target','saturn','moon','sun'])assert.ok(cam[layer][2]>=0)
  views++
 }
 const atEnd={...state(),p:1},planet=camera(atEnd,A),comparison=camera({...atEnd,weights:[0,0,0,1]},A)
 close(comparison.target[2]/comparison.earth2[2],C.earths)
 assert.ok(Math.hypot(comparison.target[0]-comparison.earth2[0],comparison.target[1]-comparison.earth2[1])>comparison.target[2]+comparison.earth2[2])
 for(const body of [comparison.target,comparison.earth2,planet.target]){
  assert.ok(Math.abs(body[0])+body[2]<A*.5)
  assert.ok(Math.abs(body[1])+body[2]<.5)
 }
 for(const st of [{...atEnd,spin:[0,0]},{...atEnd,spin:[-.62,.07]}]){
  const cam=camera(st,A)
  for(let i=0;i<8;i++){
   const loc=[cam.target[0]+.47*cam.target[2]*Math.cos(i*.79),cam.target[1]+.46*cam.target[2]*Math.sin(i*.79)]
   const n=transform(cam.targetBasis,rayOnGlobe(loc,cam.target,st.zoom))
   const spin=findLanding(st,A,loc,cam),end=camera({...st,spin,zoom:1.32},A)
   const n2=transform(end.targetBasis,rayOnGlobe([0,-.125],end.target,1.32))
   const miss=Math.hypot(...n.map((q,a)=>q-n2[a]))
   assert.ok(miss<.018,'landing error '+miss+' at '+width+'x'+height)
   landings++
  }
 }
 for(let j=0;j<120;j++){
  const phase=2*Math.PI*j/120
  const tilt=.095+1.425*Math.abs(Math.sin(j*.41))
  const roll=4*Math.sin(j*.29)
  const cam=camera({...atEnd,phase,tilt,roll,weights:[0,1,0,0]},A)
  assert.ok(Math.abs(cam.target[0])+cam.target[2]<A*.5)
  assert.ok(Math.abs(cam.target[1])+cam.target[2]<.5)
  const [x,y,z]=cam.off
  close(Math.hypot(x,y,z),cam.orbitTrack.r)
  phases++
 }
 for(const cross of [-2.26,-1.5,0,1.5,2.26]){
  const cam=camera({...atEnd,weights:[0,0,1,0],cross},A)
  close(cam.target[2]/cam.star[2],C.ratio)
  const [loss,x,y]=transitAt(cross)
  close((cam.target[0]-cam.star[0])/cam.star[2],x)
  close((cam.target[1]-cam.star[1])/cam.star[2],y)
  assert.ok(Math.abs(cross)>2?loss===0:loss<0)
 }
}
const m=env.observations.model
const contact=m.filter(row=>row[1]<-.01)
close(contact.at(-1)[0]-contact[0][0],C.hours,.021)
close(-transitAt(0)[0]*1e-6,C.depth,1e-6)
close(transitAt(0)[2],C.b,.0005)
close(transitAt(0)[1],0)
assert.ok(m.every((v,i)=>v[1]<=0&&(!i||v[2]>m[i-1][2])))
assert.equal(makeStars().length,16000*8)
assert.deepEqual(makeStars(2),makeStars(2))
console.log('Geometry verified across '+setups.length+' viewport shapes, '+views+' flight frames, '+landings+' direct landings and '+phases+' orbit positions.')

