// The flight is a reversible continuous camera track. All apparent distances are
// art-directed. We preserve size ratios in the comparison and transit views.
const CONSTANTS={period:14.24516767,hours:3.459,ratio:.03321,b:.249,depth:.001284,earths:2.62,lightYears:231}
const SITES=[
  [0,'Earth'],[.168,'Moon'],[.342,'Saturn'],[.436,'Solar System'],
  [.596,'Interstellar space'],[.828,'TOI-2215'],[1,'TOI-2215']
]
const MODES=['planet','orbit','transit','size']
const lerpList=(a,b,t)=>a.map((v,i)=>mix(v,b[i],t))
const combine=(rows,w)=>rows[0].map((_,i)=>rows.reduce((a,v,j)=>a+v[i]*w[j],0))
const sum=(a,b)=>[a[0]+b[0],a[1]+b[1]]
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]]
const distance=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1])
const point=(x,y,angle)=>[x*cos(angle)-y*sin(angle),x*sin(angle)+y*cos(angle)]
const frameAt=(z,keys)=>{
 // C1 Hermite interpolation with zero slopes at extrema. No backward zoom at cuts.
 let i=1
 while(i<keys.length&&keys[i][0]<z)i++
 if(i===keys.length)return keys[i-1].slice(1)
 if(z<=keys[0][0])return keys[0].slice(1)
 let left=keys[i-1],right=keys[i],dt=right[0]-left[0],k=(z-left[0])/dt
 const slope=(j,c)=>{
  let a=keys[j-1],b=keys[j],d=keys[j+1]
  if(!a||!d)return 0
  let p=(b[c]-a[c])/(b[0]-a[0]),q=(d[c]-b[c])/(d[0]-b[0])
  return p*q<=0?0:2*p*q/(p+q)
 }
 return left.slice(1).map((v,j)=>mix(v,right[j+1],smooth(k))+dt*k*(1-k)*((1-k)*slope(i-1,j+1)-k*slope(i,j+1)))
}
function track(r,phase,tilt,roll){
 return [...point(r*cos(phase),r*sin(phase)*sin(tilt),roll),r*sin(phase)*cos(tilt)]
}
// [hours, relative flux in ppm, projected x, projected y]. Both views use
// the same pointwise medians of 62,208 draws from the joint fit.
function transitAt(t){
 const m=observations.model
 const q=clamp((t-m[0][0])*(m.length-1)/(m.at(-1)[0]-m[0][0]),0,m.length-1)
 const j=Math.min(m.length-2,Math.floor(q))
 return [1,2,3].map(i=>mix(m[j][i],m[j+1][i],q-j))
}
function silhouettePosition(t){return transitAt(t).slice(1)}
function camera(state,A){
 const {p,time,drift,pan,zoom,weights,spin,tilt,phase,cross}=state
 const [planet,orbit,transit,size]=weights
 const get=a=>frameAt(p,a)
 const viewportH=state.viewportH||1080,tight=ease(645,310,viewportH)
 const short=Math.min(1,A)
 const tall=ease(1.38,.65,A)
 const fit=mix(1,short,tall)
 const portrait=A<.93
 const room=Math.min(1,A/1.17)
 const a0=mix(.705,.311,tall)
 const r0=mix(.958,.585,tall)
 const e0=[-A*.151, mix(.287,.207,tall)-r0,r0]
 const s0=[e0[0]+(r0+.011)*sin(a0),e0[1]+(r0+.011)*cos(a0)]
 const earth=get([
  [0,...e0,1.82],[.047,-.211*room,-.32+.105*tall,.653*mix(1,.65,tall),2.32],
  [.106,-.153*room,.02,.327*room,3.84],
  [.17,-.21*room,.10,.143*room,6.1],
  [.246,-.19*room,.02,.041*room,8.4],
  [.318,-.235*room,.008,.011*room,9.],
  [.403,-.14*room,.009,.002*room,9.],
  [.466,-.083*room,-.01,0,9.]])
 const moon=get([
  [0,.355*A,.273+.081*tall,.035*mix(1,.75,tall)],
  [.097,.349*room,.16,.061*room],
  [.162,.213*room,-.067,.24*room],
  [.201,.04*room,-.117,.146*room],
  [.245,-.119*room,-.049,.024*room],
  [.314,-.224*room,.007,.0023*room],[.377,-.193,.012,0]])
 const sun=get([
  [0,...s0,.022*mix(1,.6,tall)],
  [.074,.355*room,.117,.019*room],[.154,.246*room,.21,.018*room],
  [.235,.024,.126,.037*room],[.302,-.264*room,.077,.062*room],
  [.35,-.311*room,.109,.034*room],[.434,-.05,.003,.014*room],
  [.516,-.056,-.08,.0029*room],[.586,-.174,-.16,0.]])
 const saturn=get([
  [.198,A*.5+1.755*room,-.22,.739*room],
  [.278,.494*A+.354*room,-.13,.413*room],
  [.337,.131*room*(1-tall),-.014,(.251-.032*tall)*room],
  [.365,.201*room,-.022,.138*room],
  [.42,.234*room,-.078,.026*room],
  [.465,.087*room,-.071,.005*room],
  [.531,-.088,-.079,0.]])
 const travel=ease(.37,.758,p)
 const focus=ease(.691,.964,p)
 const view=ease(.793,1.,p)
 const flight=get([
  [0,-.046,.16,-.36,1.12,1.],[.134,.09,.038,-.23,1.18,.89],
  [.299,.359,.115,.065,1.11,1.2],[.448,.815,-.17,.52,1.16,1.47],
  [.548,.30,-.091,.378,.861,1.76],[.634,-.512,.143,-.244,.82,2.0],
  [.708,-.835,.075,-.57,.93,2.5],[.821,-.59,.034,-.67,1.26,1.42],
  [.932,-.231,.13,-.412,1.01,.93],[1,.047,.105,-.21,1.17,1.3]])
 let [lon,lat,bank,fov,glare]=flight
 const action=spin[0]+pan[0]*.09
 const lift=spin[1]+pan[1]*.07
 lon+=action*.25+drift*.00014
 lat+=lift*.24
 bank+=lift*.07
 const skyView=basis(lon,lat,bank)
 const mist=[travel*.165-.023*ease(0,.36,p)+.005*action,.011+.036*travel,.92*glare]
 const near=ease(0,.23,p)
 const deep=ease(.404,.559,p)*ease(.769,.646,p)
 const travelMotion=(.26+deep*.74)*state.speed
 const streak=clamp(Math.abs(travelMotion)*1.51,0,.24)*(.064+.936*deep)
 const flightVector=[.021+near*.112+travel*2.97+(p-.4)*.153+.00145*time,streak,bank*.67+action*.017,1.2+deep]
 const gaze=[.011+travel*.064+.035*pan[0],-.01+.018*pan[1]+.059*sin(travel*tau)]
 const sunPos=[...sun]
 // TOI-2215 appears ahead as a point. The camera swings from the star to the silhouette.
 const k=get([[.48,.257*room,.114,0],[.587,.106*room,.084,.00089],
  [.694,.034*room,.012,.007*room],[.742,.007*room,.015,.044*room],
  [.789,-.43*room,-.257,.542*room],[.835,-.062*room,.034,.239*room],[.88,-.168*room,.072,.195*room],
  [.944,-.331*room,.171,.099*room],
  [1,(-.51+.14*tall)*room,mix(.231,.281,tall),.046*mix(1,.64,tall)]])
 const b=get([[.754,-.054,.026,0.],[.788,-.176*room,-.101,.018*room],[.811,-.105*room,.047,.0111*room],
  [.848,.024*room,.058,.014*room],[.88,.137*room,.039,.035*room],
  [.927,.18*room,-.002,.148*room],
  [.965,.113*room,.010,.304*mix(1,short,tall)],
  [1,.049*room,.023+.025*tight,(.393-.04*tight)*fit]])
 // During the approach keep one direction of motion across the disk.
 // Camera movement changes the star's angular size, never the transit chord.
 const chord=(p-.819)/.049
 const occult=point(chord*k[2],CONSTANTS.b*k[2],-.098)
 const merge=ease(.862,.902,p)
 b[0]=mix(k[0]+occult[0],b[0],merge)
 b[1]=mix(k[1]+occult[1],b[1],merge)
 b[2]=mix(k[2]*CONSTANTS.ratio*ease(.744,.761,p),b[2],merge)
 const nearby=planet*view
 const viewBearing=action*nearby
 const viewElevation=lift*nearby
 const angle=.36+viewBearing
 // The projected star follows the light as we move around the terminator.
 const lx=-.74*cos(angle)/cos(.36),ly=.454*cos(viewBearing)+.69*sin(viewElevation)
 let dir=unit([lx,ly,.84*sin(angle)])
 const dive=ease(.24,1.32,zoom)*nearby
 dir=unit(lerpList(dir,[-.38,.86,-.158],dive))
 const bl=unit(lerpList([-.33,.19,-1.],dir,ease(.844,1.,p)))
 k[0]+=nearby*(.56-.14*tall)*room*(lx+.74)/.74
 k[1]+=nearby*(.207+.057*tall)*(ly-.454)/.454
 const starVis=1.-nearby*ease(.39,.87,sin(angle))*(1.-dive)
 b[0]+=nearby*.008*pan[0]
 b[1]+=nearby*.007*pan[1]
 b[2]*=Math.exp(zoom*view)
 if(dive>0){
  // Transition into a grazing viewpoint above the imagined cloud tops.
  const horizon=.17+.036*sin(.12*time)+.048*lift
  b[1]=Math.min(b[1],mix(b[1],horizon-b[2],dive))
  b[0]+=dive*(.199*room+.048*sin(time*.08))
  let angle=mix(.342,.375,tall)+.053*sin(time*.14)
  let sx=b[0]-room*.48*angle/.342
  let sy=b[1]+Math.sqrt(Math.max(.001,b[2]*b[2]-(sx-b[0])**2))+.026
  k[0]=mix(k[0],sx,dive)
  k[1]=mix(k[1],sy,dive)
  k[2]=mix(k[2],.082*room+.018,dive)
 }
 // Compact orbital display. The astronomical radius ratio is restored for the transit.
 let roll=mix(-.2,-1.01,tall)+state.roll
 let plane=tilt
 // A tilted orbit must stay on screen as it turns toward the camera.
 const ex=Math.hypot(cos(roll),sin(roll)*sin(plane))+.08
 const ey=Math.hypot(sin(roll),cos(roll)*sin(plane))+.08
 const radius=Math.min(.587,.412*A)*mix(1.,1.31,tall)
 const orbitalRadius=Math.min(radius,.473*A/ex,(.359-.076*tight)/ey)*Math.exp(state.orbitZoom)
 let orbitalCenter=[0,.056+.062*tight]
 let off=track(orbitalRadius,pi-phase,plane,roll)
 let orbitalStar=[...orbitalCenter,.187*orbitalRadius]
 let orbitalBody=[...sum(orbitalCenter,off),.069*orbitalRadius*(1.+.16*off[2]/orbitalRadius)]
 let orbitalLight=unit(off.map(q=>-q))
 let orbitTrack={center:orbitalCenter,r:orbitalRadius,roll,plane,phase:pi-phase}
 const companionScale=CONSTANTS.earths
 // Leave enough vertical space for both captions and both silhouettes.
 const above=Math.max(.102,76/viewportH)
 const below=Math.max(.154,121/viewportH)
 const aisle=Math.max(.072,41/viewportH)
 const maxV=(1.-above-below-aisle)/(2*(1+1/companionScale))
 const comparisonR=portrait?Math.min(Math.max(.093,maxV),A*.325):Math.min(.309-.061*tight,A*.29)
 const cR=comparisonR/companionScale
 const island=(below-above)*.5
 const scaleY=.031+.043*tight
 const scalePlanet=portrait?[0,island+cR+aisle*.5,comparisonR]:[cR+.057,scaleY,comparisonR]
 const scaleEarth=portrait?[0,island-comparisonR-aisle*.5,cR]:[-comparisonR-.057,scaleY,cR]
 const earthArrival=[-A*.5-.235,-.183,.0005,3.]
 const transitR=Math.min(.273-.057*tight,.373*A),skyY=.099+.035*tight
 const transitStar=[0,skyY,transitR]
 const [px,py]=silhouettePosition(cross)
 const transitPlanet=[px*transitR,skyY+py*transitR,transitR*CONSTANTS.ratio]
 let target=combine([b,orbitalBody,transitPlanet,scalePlanet],weights)
 let star=combine([k,orbitalStar,transitStar,[-A*.5-.5,.43,.009]],weights)
 let targetDir=unit(combine([bl,orbitalLight,[0,0,-1],[-.68,.58,.726]],weights))
 let earth2=lerpList(earthArrival,[...scaleEarth,3.7],size)
 let spinB=state.axial+action*.93
 const targetBasis=basis(.508+spinB,.079+lift+.181*sin(state.orbitClock)*orbit,mix(.362,.174,orbit)-lift*.085)
 let light=unit(lerpList([.85,.724,-.395],[.94,.42,.768],ease(0,.152,p)))
 let earthBasis=basis(.12+drift*.0037+action+near*.43,.517+lift-.229*near,.14+.17*near)
 return {A,tall,portrait,fit,room,skyView,mist,flightVector,gaze,fov,earth,earth2,earthBasis,light,sun:sunPos,moon,saturn,travel,deep,star,starVis,target,targetDir,targetBasis,dive,focus,nearby,action,lift,orbitTrack,off,transitStar,scaleEarth}
}
function circleOrbit(c,r,plane,roll,phase,alpha,ink=[1.0,.79,.54]){
 if(alpha<.002||r<.002)return
 gfx.draw('orbit',{uniforms:{path:[c[0],c[1],r],orientation:[roll,Math.max(.025,sin(plane)),phase,alpha],ink},mode:'add'})
}
function glowFactor(light,blocker){
 let d=distance(light,blocker)
 return ease(-.9,1.28,(d-blocker[2])/Math.max(.006,light[2]))
}
function drawHome(state,layout){
 const {p,time,drift}=state
 const {A,sun,earth,moon,light,earthBasis,saturn,room,action,lift}=layout
 const a=ease(.576,.478,p)
 const [sx,sy,r]=sun
 const c=[sx,sy]
 const solarAlpha=ease(.268,.424,p)*ease(.529,.446,p)
 if(solarAlpha>0){
  let rad=frameAt(p,[[.268,1.257],[.39,.49],[.429,.36],[.494,.083],[.53,.012]])[0]*room
  const angle=-.109+.13*sin(p*9)
  for(let j=0;j<7;j++){
   const rr=rad*[.139,.219,.311,.434,.744,1.0,1.41][j]
   const ph=2.39*j+drift*.24/(j+2)
   circleOrbit(c,rr,.39,angle,ph,solarAlpha*(.187-.009*j),[.92,.75,.51])
   if(j!==5&&j!==2){
    let pos=sum(c,track(rr,ph,.39,angle))
    gfx.body('moon',pos,clamp(rr*.019,.0014,.0068),basis(.3*j,.2,.11),unit([...sub(c,pos),.17]),solarAlpha)
   }
  }
 }
 if(r>.0002){
  gfx.sun(c,r,1.,a)
  gfx.flare(c,r,.119*ease(.388,.218,p)+.013,.67,.158*a)
 }
 if(earth[2]>.0004){
  gfx.body('earth',earth.slice(0,2),earth[2],earthBasis,light,ease(.451,.355,p),earth[3])
 }
 if(moon[2]>.0005){
  let moonL=unit(lerpList([-.7,-.6,.1],[.38,.951,.016],ease(.01,.183,p)))
  gfx.body('moon',moon.slice(0,2),moon[2],basis(.054+.48*ease(.085,.243,p)+action,.031+lift,.18-.56*ease(.01,.223,p)),moonL)
 }
 if(p>.20&&saturn[2]>.001){
  let angle=-.348+.13*sin(20*p)
  const facing=clamp(.329+.056*sin(12*p)+lift*.48,.063,.88)
  gfx.body('saturn',saturn.slice(0,2),saturn[2],basis(.35+.014*time+action,facing,angle),unit([-.95,.14,.16]),ease(.21,.245,p)*ease(.535,.46,p),13.)
 }
 const flare=glowFactor(sun,earth)*glowFactor(sun,saturn)*glowFactor(sun,moon)
 const near=ease(.385,.03,p)
 if(r>.0002){
  const z=flare*a
  gfx.flare(c,r,.004+.023*near+r*1.2,.61+.195*near,(.64+near*.83)*z,[1.62,.79,.35])
 }
}
function drawDestination(state,layout){
 const {p,weights,zoom}=state
 const {star,target,targetDir,targetBasis,off,orbitTrack,earth2,room}=layout
 const [world,orbit,transit,scale]=weights
 const center=star.slice(0,2),r=star[2],planet=target.slice(0,2),R=target[2]
 const active=ease(.5,.598,p)*(1-scale)*layout.starVis
 const behind=orbit>.93&&off[2]<0.
 const renderWorld=()=>{
  if(R<.00025)return
  const show=ease(.742,.76,p)
  const focal=mix(3.29,1.29,ease(0,1.37,zoom))
  if(transit>.989||p<.862)gfx.body('silhouette',planet,R,targetBasis,targetDir,show)
  else gfx.body('azure',planet,R,targetBasis,targetDir,show,focal,layout.dive)
 }
 let epoch=ease(.848,.879,p)*ease(.926,.885,p)
 if(epoch>.001)circleOrbit(center,star[2]*4.03,.044,-.12,pi*.47,.46*epoch,[.94,.69,.42])
 if(orbit>.003)circleOrbit(orbitTrack.center,orbitTrack.r,orbitTrack.plane,orbitTrack.roll,orbitTrack.phase,orbit)
 if(behind)renderWorld()
 if(r>.0001&&active>.001){
  gfx.sun(center,r,0.,active)
  gfx.flare(center,r,r*.73+.006,.66,(.49+.26*orbit)*active,[1.36,.43,.11])
 }
 if(!behind)renderWorld()
 if(scale>.005){
  gfx.body('earth',earth2.slice(0,2),earth2[2],basis(.25+state.drift*.007+layout.action,.353+layout.lift,.3),unit([-.68,.58,.726]),scale,earth2[3])
 }
 let backlight=glowFactor(star,target)
 if(r>.0002&&active>.001)gfx.flare(center,r,.011+r*.245,.54,(1.-transit*.97)*active*(behind?1:backlight)*.738,[1.57,.7,.31])
}
function renderScene(state,A){
 const layout=camera(state,A)
 gfx.begin(state.time,layout.skyView,layout.mist,layout.flightVector,layout.gaze,layout.fov,[layout.travel,layout.deep])
 if(state.p<.578)drawHome(state,layout)
 if(state.p>.48)drawDestination(state,layout)
 gfx.finish(.465+.133*layout.deep,layout.target,Math.max(state.weights[2],ease(.745,.772,state.p)*ease(.899,.858,state.p)))
 return layout
}
function initialState(){
 return {p:0,time:0,drift:0,pan:[0,0],zoom:0,orbitZoom:0,weights:[1,0,0,0],speed:0,spin:[0,0],roll:0,tilt:.453,phase:.68,axial:0,cross:-.55,orbitClock:0}
}
