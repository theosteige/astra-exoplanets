"""Blind and forced ephemeris checks and scalar clock diagnostics."""
from detect import *
from identity import associations
def metric(z,w):
 n=len(z)
 if not n:return dict(n=0,z=None,error=None,depth=None,loo=None,positive=0)
 a=z*w;v=w*w;V=v.sum();b=int(np.argmax(a))
 z0=a.sum()/np.sqrt(V);sig=1./np.sqrt(V);res=z-z0*sig*w
 return dict(n=n,z=float(z0),error=float(sig),depth=float(z0*sig),loo=float((a.sum()-a[b])/np.sqrt(V-v[b]))if n>1 else None,positive=int(np.sum(z>0)),chi=float(res@res),n_eff=float(V*V/(v@v)),strongest=float(z.max()),weight_fraction=float(v.max()/V))
def grid(p,e,h,t,f,s,window=2.1):
 org,z,w,scale=mapping(t,f,s,h,window)
 def probe(e=e,p=p,sg=1):
  ix,zz,v=fold(p/STEP,(e-org)/STEP,z,w,sg)
  return org+ix*STEP,zz,v
 return probe
def lag(p,x):return (x+p*.5)%p-p*.5
def known(star,planet,base,primary):
 meta,t,f,s=read(star,base);key=star['key']
 h=float(planet['pl_trandur']);p=float(planet['pl_orbper']);e=float(planet['pl_tranmid'])-2457000.
 g=grid(p,e,h,t,f,s);x,z,w=g()
 forced=metric(z,w);looper={str(q):metric(*g(e+q/86400.)[1:])['z']for q in (-70,-10,-5,5,10,70)}
 blind=load(primary/(key+'.json'));hits=[]
 center=(t.max()+t.min())*.5
 for sign in ['dip','bright','dip_pair','bright_pair']:
  for i,r in enumerate(blind[sign]):
   dt=abs(lag(p,r['E']-e));drift=abs(r['P']-p)*np.ptp(t)/p
   if dt*24<=h*.5 and drift*24<=h:
    hits.append(dict(sign=sign,rank=i+1,P=r['P'],E=r['E'],D=r['D'],z=r['z'],depth=r['ppm'],center_offset_h=dt*24,end_drift_h=drift*24))
 return dict(pl_name=planet['pl_name'],index=int(star['index']),key=key,forced=forced,time_offsets=looper,events=np.round(np.c_[x,z,1/w],7).tolist(),blind_matches=hits)
def run(base,primary):
 out=[];meta={s['key']:s for s in associations(base)}
 for planet in table(D/'published.csv'):
  key=planet['SOURCE_ID'];st=table_rows()[key];r=known(st,planet,base,primary);r['association']=meta[key]['status'];out.append(r)
  print(r['pl_name'],r['association'],r['forced']['n'],round(r['forced']['z']or 0,2),[(x['sign'],x['rank'])for x in r['blind_matches']][:4],flush=True)
 return out
if __name__=='__main__':
 a=run(D/'reduced',D/'primary');p=D/'controls.json'
 if p.exists():assert load(p)==a
 else:record(p,a)
