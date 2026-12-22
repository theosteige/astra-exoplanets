// Build a stream of GPU commands from the exact camera and draw passes used by the site.
// Usage from the project directory: node film/frames.mjs fps firstFrame frameCount [aspect] [stride]
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs'
import { runInNewContext } from 'node:vm'
const [fps=30,first=0,count=fps*120,aspect=16/9,stride=1]=process.argv.slice(2).map(Number)
mkdirSync('qa',{recursive:true})
let seconds=0
const el={children:[],style:{},hidden:true,setAttribute(){},getAttribute(){return ''}}
let batch=[],target=0,elapsed=0
const env={
 test:null,audio:null,document:{getElementById(){return el}},matchMedia:()=>({matches:false}),
 performance:{now(){return seconds*1000}},
 aspect,observations:JSON.parse(readFileSync('web/transit.json','utf8')),
 bindTo:i=>target=i,
 setTime:t=>elapsed=t,
 submit:(key,{uniforms={},box=[0,0,aspect/2,.5],images={},mode='over'}={})=>{
  batch.push([target,key,mode,{...uniforms,box,t:elapsed},images])
 }
}
const sources=['engine','pipeline','journey','control'].map(n=>readFileSync('web/'+n+'.js','utf8')).join('\n').replace('@CHECK@','')
runInNewContext(sources+`
const buffers=Array.from({length:6},(_,j)=>({target:'fb'+j}))
gfx=passes(submit,bindTo,buffers,setTime)
globalThis.stars=makeStars()
globalThis.next=(dt,now,draw)=>{
 update(dt,now)
 if(draw)renderScene(state,aspect)
 return [state.p,panel,state.zoom,state.phase,state.cross,...state.weights]
}
startAuto()
`,env)
writeFileSync('qa/stars.bin',Buffer.from(env.stars.buffer))
for(let i=0;i<first+count;i++){
 seconds=i/fps
 const draw=i>=first&&(i-first)%stride===0
 batch=[]
 const state=env.next(i?1/fps:0,seconds,draw)
 if(draw)process.stdout.write(JSON.stringify({i,seconds,state,batch})+'\n')
}
