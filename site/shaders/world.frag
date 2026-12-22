in vec2 P;
uniform mat3 surface;
uniform vec3 sunDir;
uniform sampler2D albedo,nightMap,clouds,normals,ocean,plasma;
uniform float alpha;
#ifdef AZURE
uniform sampler3D density;
#endif
uniform float focal;
uniform float detail;
uniform float atmosphere;

out vec4 frag;
const vec3 teal=vec3(.14,.67,1.3);

vec3 glowCurtain(vec2 coord,float night,float f){
 float lon=coord.x*TAU;
 float phase=sin(lon*4.+t*.047)+.25*sin(lon*13.-t*.16)+.33*sin(lon*7.+t*.13);
 float oval=abs(coord.y-.5)-.355+.017*phase;
 vec2 a=vec2(coord.x*3.-t*.001,coord.y*.38+phase*.013);
 float band=texture(plasma,a).g;
 float bolts=texture(plasma,a*vec2(2.03,.096)).r;
 float w=gauss((oval+.012*band)*60.)*(.2+bolts*bolts)*(band*.8+.52);
 return mix(vec3(.03,.94,.536),vec3(.31,.11,.81),smoothstep(-.01,.016,oval))*w*night*f*max(.16,sin(lon*2.+.23*t));
}
void main(){
 vec2 p=(P-box.xy)/box.z*(1.+atmosphere*.11);
 float r=length(p);
 float rim=1./(screen.y*box.z/(1.+atmosphere*.11));
 float a=1.-smoothstep(1.-rim*.62,1.+rim*.62,r);
 if(r>1.+.105*atmosphere+rim)discard;
 float f=max(focal,.46);
 vec3 O=vec3(0.,0.,sqrt(1.+f*f));
 vec3 D=normalize(vec3(p,-f));
 vec3 tangent=O-D*dot(O,D);
 float disc=1.-dot(tangent,tangent);
 float mu=sqrt(max(0.,disc));
 vec3 N=normalize(tangent-D*mu),V=-D,L=normalize(sunDir);
 vec3 N_body=surface*N;
 vec2 uv=sphereUV(N_body);
 vec3 L_body=surface*L;
 float lit=dot(N,L),sunset=1.-smoothstep(-.055,.28,lit);
 float daylight=smoothstep(-.16,.32,lit);
 float night=1.-smoothstep(-.25,.025,lit);
 float low=1.-sat(mu),limb=pow(low,3.1), grazing=pow(low,7.);
 float outer=max(0.,length(tangent)-1.);
 float ang=sat(dot(V,-L));
 vec3 col=vec3(0.);
 vec3 amb=vec3(.0021,.0045,.012);
 float direct=sqrt(max(0.,lit));
 vec3 redlight=mix(vec3(1.5,.49,.145),vec3(1.06,1.02,.975),smoothstep(.0,.31,lit));
 float lightSide=smoothstep(-.14,.28,lit);
 vec3 hemi=vec3(.012,.027,.058)*(.45+.55*daylight);
 vec3 tint=mix(vec3(.014,.205,1.38),vec3(.019,.4,1.46),daylight);
 float haloGain=1.;
 vec3 aurora=vec3(0.);
 #ifdef EARTH
 vec3 land=field(albedo,uv).rgb;
 float sea=field(ocean,uv).r;
 vec3 bump=field(normals,uv).rgb*2.-1.;
 vec3 east=normalize(cross(vec3(0.,1.,0.),N_body)+1e-6);
 vec3 north=normalize(cross(N_body,east));
 float rock=dot(L_body,normalize(N_body+bump.x*east*1.6+bump.y*north*1.6));
 vec3 surfaceColor=mix(land*land*vec3(1.07,1.05,1.09),mix(vec3(.003,.019,.067),vec3(.012,.105,.21),smoothstep(.28,.83,land.g)),sea);
 // Separate cloud sphere, displaced shadow footprint and sun-facing cloud slopes.
 vec3 cloudN=normalize(surface*(tangent-D*sqrt(max(0.,1.006-dot(tangent,tangent)))));
 vec2 wind=vec2(t*.00023,0.);
 vec2 nc=sphereUV(cloudN)+wind;
 vec2 shadowUV=sphereUV(normalize(N_body+L_body*(.0021/max(.17,lit))))+wind;
 vec2 sunnyUV=sphereUV(normalize(cloudN+.0017*L_body))+wind;
 float cloud=field(clouds,nc).r,shadow=field(clouds,shadowUV).r,alt=field(clouds,sunnyUV).r;
 float cap=field(clouds,nc*vec2(4.,3.)+t*.00017).r;
 float shape=clamp(cloud*1.32+cloud*(cap-.5)*.27,0.,1.);
 float relief=clamp(1.+1.56*(cloud-alt),.41,1.74);
 float web=field(nightMap,uv).r;
 vec2 cityTile=uv*vec2(39500.,19750.);
 float suburb=hash(floor(cityTile))*.74+.26*hash(floor(cityTile*.52));
 float granular=1.-smoothstep(1.,4.,length(fwidth(cityTile)));
 float cities=powp((web-.027)*1.36,1.7)*mix(1.,.37+suburb*1.3,granular);
 vec3 city=vec3(2.15,.84,.23)*cities*(.25+.75*(1.-cloud))*night;
 vec3 cloudLight=mix(vec3(.98,.26,.076),vec3(1.02,1.015,1.),smoothstep(-.055,.24,lit));
 float distant=max(lit+.13,0.)*smoothstep(-.196,.17,lit);
 vec3 skyShade=cloudLight*sqrt(distant)*relief+hemi*.3;
 float waves=powp(sat(dot(reflect(-L,N),V)),92.);
 float spec=waves*(.26+1.9*pow(low,3.))*sea*(1.-cloud*.66)*smoothstep(-.055,.15,lit);
 col=surfaceColor*(hemi+max(0.,.94*rock+.06*lit)*redlight*1.3)*(1.-shadow*.78)+redlight*spec;
 col=mix(col,skyShade,powp(shape,.81))+city;
 col+=glowCurtain(uv,night,.14);
 vec3 air=vec3(.011,.064,.17);
 col+=air*(powp(daylight,1.45)*(.11+low*1.27)+.022);
 // A warm, short path through the ozone layer just before the Sun clears the limb.
 float yellow=smoothstep(-.055,.017,lit)*(1.-smoothstep(.024,.28,lit));
 col+=vec3(.87,.209,.016)*yellow*powp(shape,.79)*(.1+.36*low);
 #endif
 #ifdef AZURE
 // Advect the texture in two offset phases, so the flow never resets in view.
 float Y=uv.y*PI;
 float stream=.39*sin(Y*16.)+.23*cos(Y*41.)+.20*sin(Y*67.+1.);
 vec2 spin=vec2(.012*stream,.00033*sin(uv.x*TAU*17.));
 vec2 wind=field(plasma,uv*vec2(1.,1.)+vec2(.004*t,.01)).rg-.5;
 vec2 dP=spin+wind*vec2(.002,.00066);
 float u=fract(.028*t),v=fract(.028*t+.5);
 vec2 locA=uv+dP*(u-.5),locB=uv+dP*(v-.5);
 float flowMix=abs(u-.5)*2.;
 vec3 gas=mix(field(albedo,locA).rgb,field(albedo,locB).rgb,flowMix);
 // Sunward samples of the moving bands give the raised cloud decks relief.
 vec2 offset=gradUV(sphereUV(normalize(N_body+.003*L_body))-uv);
 float ridge=mix(field(albedo,locA+offset).r,field(albedo,locB+offset).r,flowMix);
 float cloudSlope=gas.r-ridge;
 float shadowLength=1.-smoothstep(.0,.86,lit);
 float relief=clamp(1.+cloudSlope*(.35+.68*shadowLength),.53,1.39);
 vec2 circ=uv*vec2(1.,1.)+vec2(.11+.00031*t,.003);
 float high=field(clouds,circ).r;
 float wave=field(plasma,uv*vec2(3.,1.)-vec2(.00086*t,.0001)).r;
 vec3 fog=mix(vec3(.16,.36,.57),vec3(.87,.955,1.),gas.g);
 gas=mix(gas,fog,high*.295);
 gas*=.94+.114*wave;
 vec3 base=gas*gas*vec3(.84,.96,1.16);
 base.b+=.056*gas.g;
 vec3 haze=vec3(.028,.082,.17)*pow(low,2.2);
 vec3 beam=mix(vec3(1.53,.58,.25),vec3(1.09,1.0,1.01),smoothstep(-.076,.59,lit));
 float polar=smoothstep(.29,.46,abs(uv.y-.5));
 float wrap=smoothstep(-.245,.39,lit);
 vec3 skyLight=vec3(.042,.076,.13)*(.086+.914*wrap);
 float shade=powp((lit+.16)/1.16,.87)*smoothstep(-.18,.31,lit);
 col=base*(shade*beam*1.27*relief+skyLight)+haze*(.18+.97*wrap);
 col+=vec3(.06,.105,.172)*polar*wrap*.65;
 // A thin emitting shell, seen edge-on near either magnetic pole.
 if(night>.005&&abs(N_body.y)>.62&&disc>-.075){
  float altStep=1./8.;
  for(int i=0;i<8;i++){
   float alt=(float(i)+.5)*altStep;
   float radius2=disc+.003+.069*alt;
   if(radius2<=0.)continue;
   vec3 pole=normalize(surface*(tangent-D*sqrt(radius2)));
   float u=atan(pole.x,pole.z)/TAU+.5;
   float az=u*TAU;
   float r=abs(pole.y)-.871+.019*sin(3.*az+.29*t)+.014*sin(7.*az-.117*t);
   vec3 arc=textureLod(plasma,vec2(u*2.+.0028*t,.65+.41*r),.9).rgb;
   float folds=.004*sin(az*18.+.35*t)+.013*(arc.r-.53)+.021*(arc.g-.5);
   float band=gauss((r+folds+.008*alt)*102.)+.27*gauss((r+folds)*37.);
   float ray=.64+.39*sin(az*3.-.28*t)+.38*arc.g+.31*arc.b;
   float wind=textureLod(plasma,vec2(u*3.+.004*t,.2+.056*alt),1.5).r;
   float plume=powp(sat((wind-.24)*1.14+.1),1.7);
   vec3 gasLight=mix(vec3(.054,1.,.56),vec3(.34,.058,.97),smoothstep(.3,.88,alt));
   aurora+=gasLight*altStep*ray*band*(.32+.77*plume)*powp(1.-alt,.87);
  }
  aurora*=night*.85*smoothstep(-.071,.001,disc);
  aurora+=glowCurtain(uv,night,.13)*a;
 }
 // Slowly evolving light from storms beneath the dark hemisphere.
 vec3 cell=textureLod(density,N_body*2.13+wind.x*.023+.0014*t,1.1).rgb;
 float underlight=smoothstep(.73,.986,cell.r+.158*gas.b)*smoothstep(.65,.97,cell.b);
 float pulse=powp(.5+.5*sin(t*1.51+dot(N_body,vec3(17.,22.,18.))+.65*cell.g),14.);
 col+=vec3(.32,.635,.97)*underlight*pulse*night*(.28+.72*high)*.59;
 col+=vec3(.11,.38,.67)*limb*.14*(.18+wrap);
 tint=mix(vec3(.013,.41,.85),vec3(.18,.73,1.18),daylight);
 haloGain=1.24-.34*detail;
 if(detail>.03&&disc>0.){
  vec3 start=surface*tangent;
  vec3 sight=surface*D;
  float z0=mu,top=sqrt(.036+disc);
  vec3 scatter=vec3(.0);
  float T=1.;
  float dx=(top-z0)/12.;
  float rand=hash(gl_FragCoord.xy);
  for(int i=0;i<12;i++){
   if(T<.01)break;
   float dz=(float(i)+.334+.26*rand)*dx;
   vec3 hit=start-sight*(top-dz);
   vec3 ray=hit*vec3(9.,11.,9.)+vec3(t*.024,0.,0.);
   vec3 boil=textureLod(density,ray*.38,.2).rgb;
   vec3 turb=textureLod(density,ray+boil*.36,.5).rgb;
   float height=(length(hit)-1.)*55.6;
   vec3 wisps=textureLod(density,ray*4.71+turb*.455+boil*.31+vec3(.01*t,.026*t,0.),.25).rgb;
   float cloud=.38*boil.r+.24*boil.b+.23*turb.r+.15*turb.g;
   cloud+=.099*(wisps.r-.5)+.076*(wisps.g-.5);
   float peak=mix(.19,.66,high)+.27*gas.r;
   float sky=cloud-.45*max(0.,height-peak)+.081*gas.g;
   float dens=smoothstep(.51,.73,sky)*smoothstep(.055,.45,height)*(1.-smoothstep(.75,1.,height));
   if(dens<.001)continue;
   float alpha=1.-exp(-dx*dens*365.);
   vec3 beamStep=L_body*vec3(.061,.075,.061);
   float excess=textureLod(density,ray+beamStep+boil*.36,.74).r;
   float shadowCloud=textureLod(density,ray+beamStep*2.18+boil*.36,.97).r;
   float frost=textureLod(density,ray*4.71+1.37*beamStep+turb*.455+boil*.31+vec3(.01*t,.026*t,0.),.44).r;
   float occluded=smoothstep(.32,.76,.71*excess+.29*shadowCloud-.33*height);
   float sunlight=smoothstep(-.18,.41,lit+.11*height);
   float occlusion=clamp(.47+1.71*(turb.r-excess)+.67*height+.64*(wisps.r-frost)-.42*occluded,.17,1.29);
   vec3 glass=mix(vec3(.104,.207,.34),vec3(.83,.894,.99),occlusion);
   vec3 radiance=vec3(1.15,.524,.21)*smoothstep(.01,.32,lit+.23*height)*smoothstep(.04,.9,height)*powp(1.2-excess,2.);
   glass+=radiance*1.82;
   vec3 clouds=glass*(.108+sunlight*occlusion*beam)*(.89+.215*turb.b+.102*wisps.g);
   scatter+=T*alpha*clouds;T*=1.-alpha;
  }
  col=mix(col,col*T+scatter,.88*detail);
  col+=vec3(.38,.159,.11)*detail*powp(1.-mu,2.8)*smoothstep(.015,.59,lit);
  float afterglow=gauss((p.x+.311)*3.66)*gauss((p.y-.935)*10.);
  col+=vec3(1.62,.456,.063)*afterglow*detail*(.32+.71*high);
 }
 #endif
 #ifdef MOON
 vec3 lunar=field(albedo,uv).rgb;
 vec3 E=normalize(cross(vec3(0.,1.,0.),N_body)+1e-7);
 vec3 B=normalize(cross(N_body,E));
 vec3 crater=normalize(N_body+1.54*(E*(lunar.g-.50)+B*(lunar.b-.5)));
 float sunAngle=max(.0,dot(crater,L_body));
 float lambert=sunAngle/(max(.13,mu)+sunAngle);
 float grazingMoon=smoothstep(-.098,.12,lit);
 float reflectance=powp(lunar.r,1.78);
 float bill=reflectance*(1.76*lambert+.68*sunAngle)*grazingMoon;
 col=bill*vec3(1.14,1.04,.916)+vec3(.009,.014,.03)*reflectance;
 #endif
 #ifdef SATURN
 vec3 sand=field(albedo,uv).rgb;
 sand=clamp((sand-.7)*1.65+.64,0.,1.);
 float fine=field(plasma,uv*vec2(1.,5.)).r;
 sand*=.963+.051*fine+.013*sin(uv.y*615.4+fine);
 float latitude=N_body.y;
 float hit=-latitude*(L_body.y>=0.?1.:-1.)/max(.001,abs(L_body.y));
 float rad=length((N_body+hit*L_body).xz);
 float shadow=1.-.83*step(.001,hit)*texture(ocean,vec2(sat((rad-1.16)/1.17),.5)).a*step(1.16,rad)*step(rad,2.33);
 col=sand*sand*(hemi*1.23+shadow*vec3(1.31,1.02,.836)*powp(lit,.69));
 col+=vec3(.155,.17,.19)*low*low*daylight;
 tint=vec3(.82,.51,.21);
 #endif
 #ifdef SILHOUETTE
 col=vec3(.0004,.001,.0021);
 #endif
 if(atmosphere>0.){
  float twi=smoothstep(-.21,.19,lit);
  float corona=(.016+.965*twi)*haloGain;
  float ray=exp(-outer*147./atmosphere),mie=exp(-outer*411./atmosphere);
  float path=exp(-outer*48./atmosphere);
  float gold=gauss((lit-.077)*6.25)*smoothstep(.05,.84,ang);
  tint=mix(tint,vec3(2.,.74,.235),gold*.75);
  vec3 hazeCol=tint*corona;
  col=mix(col,hazeCol*1.22,.78*limb);
  col+=vec3(1.06,1.25,1.47)*grazing*(.002+.74*twi);
  float fade=1.-smoothstep(.042*atmosphere,.104*atmosphere,r-1.);
  vec3 rimColor=(hazeCol*(ray*.84+path*.088)+corona*vec3(.67,.89,1.)*mie)*fade;
  frag=vec4((col*a+rimColor*(1.-a)+aurora)*alpha,(a+(1.-a)*ray*.27*fade)*alpha);
 }else frag=vec4(col*a*alpha,a*alpha);
}
