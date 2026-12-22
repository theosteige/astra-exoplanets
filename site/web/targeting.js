// Invert the exact perspective ray used by world.frag. This lets a tap fly to
// the selected bands or storm, even when the globe has already been turned.
function rayOnGlobe(plane,body,zoom){
 const x=(plane[0]-body[0])/body[2],y=(plane[1]-body[1])/body[2]
 const f=mix(3.29,1.29,ease(0,1.37,zoom)),L=Math.sqrt(1+f*f)
 const d=f*f+x*x+y*y
 const k=(L*f-Math.sqrt(Math.max(0,d-L*L*(x*x+y*y))))/d
 return unit([x*k,y*k,L-f*k])
}
function transform(m,n){
 return [0,1,2].map(i=>m[i]*n[0]+m[3+i]*n[1]+m[6+i]*n[2])
}
function findLanding(s,A,pos,view,requested=1.32){
 const n=rayOnGlobe(pos,view.target,s.zoom)
 const target=transform(view.targetBasis,n)
 // Put the tapped region just below the horizon, in the near cloud layer.
 let projected={...s,spin:s.spin.slice(),zoom:requested,pan:[0,0],weights:[1,0,0,0]}
 const query=spin=>{
  projected.spin=spin
  const frame=camera(projected,A)
  return transform(frame.targetBasis,rayOnGlobe([0,-.125],frame.target,requested))
 }
 const dot=(a,b)=>a.reduce((r,n,i)=>r+n*b[i],0)
 // Bounded Gauss–Newton solve in the same yaw / pitch as the drag controls.
 let spin=s.spin.slice()
 for(let i=0;i<8;i++){
  const current=query(spin),res=target.map((t,k)=>t-current[k])
  if(dot(res,res)<.000003)break
  const diff=n=>query(spin.map((v,j)=>v+(n===j?.001:0))).map((v,j)=>(v-current[j])*1000)
  const dx=diff(0),dy=diff(1)
  const a=dot(dx,dx)+.005,b=dot(dy,dy)+.005,c=dot(dx,dy)
  const d=a*b-c*c,x=dot(res,dx),y=dot(res,dy)
  spin[0]=clamp(spin[0]+clamp((x*b-c*y)/d,-.29,.29),s.spin[0]-1.58,s.spin[0]+1.58)
  spin[1]=clamp(spin[1]+clamp((y*a-c*x)/d,-.29,.29),-1.21,1.21)
 }
 return spin
}

// Project a tap onto the orbit. Looking for the closest arc also works when
// the orbit is nearly edge-on, where dividing by sin(tilt) magnifies noise.
function phaseAtPoint(x,y){
 const curve=layout.orbitTrack,center=worldXY(curve.center)
 const [a,b]=point((x-center[0])/H,(center[1]-y)/H,-curve.roll)
 const u=curve.r,v=u*sin(curve.plane)
 const error=t=>(a-u*cos(t))**2+(b-v*sin(t))**2
 let nearest=0,distance2=Infinity
 for(let j=0;j<72;j++){
  const q=tau*j/72,d=error(q)
  if(d<distance2){distance2=d;nearest=q}
 }
 let left=nearest-tau/72,right=nearest+tau/72
 for(let j=0;j<13;j++){
  const lo=mix(left,right,1/3),hi=mix(left,right,2/3)
  if(error(lo)<error(hi))right=hi
  else left=lo
 }
 const theta=.5*(left+right)
 return {pixels:H*Math.sqrt(error(theta)),angle:(3*pi-theta)%tau}
}
function placeInOrbit(x,y){
 halt()
 state.phase=phaseAtPoint(x,y).angle
 paused=true;syncPlay();wake()
}
function traceAtPoint(x){
 const [cx]=worldXY(layout.transitStar)
 const targetX=(x-cx)/H/layout.transitStar[2]
 let left=-2.26,right=2.26
 for(let j=0;j<19;j++){
  const mid=(left+right)*.5
  if(silhouettePosition(mid)[0]<targetX)left=mid
  else right=mid
 }
 return (left+right)*.5
}
function placeInTransit(x){
 halt();paused=true
 state.cross=traceAtPoint(x)
 syncPlay();wake()
}
