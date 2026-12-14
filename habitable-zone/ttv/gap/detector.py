"""Verify each header boundary and tabulate pair geometry across observed rolls.

HTTP receipts are a separate immutable input. This module performs no archive requests.
"""
from freeze_headers import *
import math
import header_reader as hr
def rect(v):
 p,t,m=[r['keywords']for r in v['headers']]
 assert all(z['KEPLERID']==int(v['row']['KIC'])for z in [p,t,m])
 x=m['CRVAL1P'];y=m['CRVAL2P'];w=m['NAXIS1'];h=m['NAXIS2']
 assert 0<=x<x+w<=1190 and 0<=y<y+h<=1120 and 0<=p['SEASON']<4
 assert p['QUARTER']==int(v['row']['q']) and (p['QUARTER']+2)%4==p['SEASON']
 # Pixel centers are integer detector coordinates. The continuous footprint runs from x-.5 to x+w-.5.
 return dict(channel=p['CHANNEL'],module=p['MODULE'],output=p['OUTPUT'],season=p['SEASON'],col=x,row=y,width=w,height=h,cx=x+.5*(w-1),cy=y+.5*(h-1))
def sky(a,b,year):
 def pos(v):
  dec=float(v['dec']);mult=(year-float(v['ref_epoch']))/1000.
  return float(v['ra'])+mult*float(v['pmra']or 0.)/3600./math.cos(math.radians(dec)),dec+mult*float(v['pmdec']or 0.)/3600.
 ax,ay=pos(a);bx,by=pos(b)
 return (bx-ax)*3600*math.cos(math.radians((ay+by)*.5)),(by-ay)*3600
def wings(d,delta):
 # Coughlin et al. AJ 147:119 equations 9-10. Positive delta is a brighter contaminating neighbor.
 ratio=.5*(math.exp(-(d/6.73)**2)+.406**2/(d*d+.406**2))*10**(.4*delta)
 return 1.e6*ratio/(1.+ratio),1.e6*10.*ratio/(1.+10.*ratio)
def aligned(a,b,scene,year,dx,dy):
 # Bracket either possible parity using the line joining two mask centers.
 # Padding grows by 0.18 pix/pix of radial distance to reflect unknown centering, roll and scale.
 # This identifies potential risks and is not a precision astrometric solution.
 u,v=sky(a,b,year);w=math.hypot(u,v);t=math.hypot(dx,dy)
 flags=[];sel=[]
 if not t:return [],[]
 for c in scene:
  if float(c['phot_g_mean_mag'])>=12. or c['source_id']in (a['source_id'],b['source_id']):continue
  x,y=sky(a,c,year);r=math.hypot(x,y)
  p=(x*u+y*v)/w;z=(x*v-y*u)/w
  col=min(abs(p*dx+sign*z*dy)for sign in (-1.,1.))/(3.98*t)
  # Both the nominal and precautionary projected alignment are recorded.
  item=(c['source_id'],round(r,3),round(col,3))
  if col<=10.+2.+.18*r/3.98:flags.append(item)
  if col<=4.:sel.append(item)
 return flags,sel
def assess(rows_pair,r1,r2,meta,cones):
 left,right=rows_pair;k=left['KIC'];j=right['KIC'];q=int(left['q']);a=rect(r1);b=rect(r2)
 assert left['pair']==k==right['pair']and left['q']==right['q'] and a['season']==b['season']
 assert left['role']=='new_geometry' and right['role']=='prior_geometry'
 same=a['channel']==b['channel'];module=a['module']==b['module']
 assert same==(module and a['output']==b['output'])
 dx=b['cx']-a['cx'];dy=b['cy']-a['cy'];d=math.hypot(dx,dy)
 gapx=max(0.,abs(dx)-.5*(a['width']+b['width']))
 gapy=max(0.,abs(dy)-.5*(a['height']+b['height']))
 gap=math.hypot(gapx,gapy)
 crossing=int(module and not same and abs(dx)<=10. and abs(dy)<=10.)
 col=int(module and abs(dx)<=10. and abs(dy)>10.)
 # Include conservative alternative based on whole aperture edges rather than centers.
 crossedge=int(module and not same and max(gapx,gapy)<=10.)
 coledge=int(module and gapx<=10. and not crossedge)
 year=2009.38+.244*(q-1);s=cones[k][0];t=cones[j][0]
 separation=math.hypot(*sky(s,t,year))
 edge,core=(aligned(s,t,cones[k][1:],year,dx,dy)if same else ([],[]))
 w,stress=wings(separation,float(meta[k]['kepmag'])-float(meta[j]['kepmag']))
 return dict(KIC=k,peer=j,q=q,season=a['season'],module=a['module'],channel=a['channel'],other_module=b['module'],other_channel=b['channel'],x=a['col'],y=a['row'],w=a['width'],h=a['height'],x2=b['col'],y2=b['row'],w2=b['width'],h2=b['height'],dx=dx,dy=dy,dx_gap=gapx,dy_gap=gapy,d_edge=round(gap,5)if same else '',distance=round(separation,5),center_mismatch=round(abs(separation/3.98-d),4)if same else '',same_channel=int(same),cross=crossing,cross_padded=crossedge,col=col,col_padded=coledge,bright_flags=json.dumps(edge,separators=(',',':')),bright_core=len(core),wing_ppm=round(w,5),wing10_ppm=round(stress,5),geometry_ok=int((not same or gap>=8.)and not crossedge))
def validate(root=D,partial=False):
 h=verify(root)
 rel=load(root/'mask_release.json');assert rel['sha256']==h and rel['kind']=='headers_only'
 assert rel['commit']=='91f6eeba038959cafde9390f9d8545e6341fb0d5'
 required=rows(root/'headers.csv');info=keyed(root/'metadata.csv');cones=load(root/'cones.json')
 data=[];files={};z=[]
 pack=root/'ranges.zip';archive=zipfile.ZipFile(pack)if pack.exists()else None
 for n in range(0,len(required),2):
  duo=required[n:n+2];pair=[]
  for r in duo:
   f=f"{r['KIC']}_{int(r['q']):02d}.json";p=root/'ranges'/f
   if partial and not archive and not p.is_file():break
   u=archive.read(f)if archive else p.read_bytes()
   v=json.loads(u);assert v['row']==r
   assert v['utc']>=rel['verified_utc']and v['utc']<=v['end']
   hr.verify(r,v['headers'],v['blocks'])
   files[f]=sha(u);pair.append(v)
  if len(pair)!=2:
   assert partial;break
  data.extend(pair)
  z.append(assess(duo,*pair,info,cones))
 if archive:
  assert set(archive.namelist())==set(files)
  archive.close()
 if not partial:assert len(z)*2==len(files)==len(data)==614
 result=[]
 for k in dict.fromkeys(v['KIC']for v in z):
  a=[v for v in z if v['KIC']==k]
  clear=[v for v in a if not(v['col']or v['cross_padded']or v['bright_core'])and v['geometry_ok']]
  result.append(dict(KIC=k,peer=a[0]['peer'],nq=len(a),seasons=' '.join(str(i)for i in sorted({v['season']for v in a})),min_gap=min((v['d_edge']for v in a if v['same_channel']),default=''),max_mismatch=max((v['center_mismatch']for v in a if v['same_channel']),default=''),same=sum(v['same_channel']for v in a),col=sum(v['col']for v in a),colpad=sum(v['col_padded']for v in a),cross=sum(v['cross_padded']for v in a),bright=sum(bool(json.loads(v['bright_flags']))for v in a),bright_core=sum(v['bright_core']>0 for v in a),clear=len(clear),selection=' '.join(str(v['q'])for v in clear),max_ppm=max(v['wing_ppm']for v in a),max10_ppm=max(v['wing10_ppm']for v in a),ok=int(all(v['geometry_ok']for v in a))))
 summary=dict(pairs=len(result),objects=len(data),header_blocks=sum(len(u['blocks'])for u in data),header_bytes=2880*sum(len(u['blocks'])for u in data),payload_requested=0,unrequested_padded_bytes=sum(x['padded_data_stop']-x['stop']for v in data for x in v['headers']),attempts=dict(Counter(str(v['attempt'])for v in data)),identical_channels=sum(v['same_channel']for v in z),minimum_edge=min((v['d_edge']for v in z if v['same_channel']),default=None),column=sum(v['col']for v in z),padded_column=sum(v['col_padded']for v in z),crosstalk=sum(v['cross_padded']for v in z),bright_core=sum(v['bright_core']>0 for v in z),clean=sum(a['clear']for a in result),fails=[v['KIC']for v in result if not v['ok']])
 assert sum(int(u['row']['bytes'])for u in data)==summary['header_bytes']+summary['unrequested_padded_bytes']
 print(summary)
 return z,result,summary,files
if __name__=='__main__':
 partial=sys.argv[1:]==['partial'];z,a,m,f=validate(partial=partial)
 if partial:
  for q in a:print(*(q[k]for k in ['KIC','nq','min_gap','max_mismatch','col','colpad','bright','bright_core','clear','max_ppm']))
 elif sys.argv[1:]==['seal']:
  with zipfile.ZipFile(D/'ranges.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as archive:
   for p in f:archive.writestr(p,(D/'ranges'/p).read_bytes())
  table(D/'orientations.csv',z);table(D/'detector.csv',a);save(D/'detector.json',dict(summary=m,receipts=f))
  assert validate()==(z,a,m,f)
 else:
  assert rows(D/'orientations.csv')==[{k:str(v)for k,v in r.items()}for r in z]
  assert rows(D/'detector.csv')==[{k:str(v)for k,v in r.items()}for r in a]
  assert load(D/'detector.json')==dict(summary=m,receipts=f)
