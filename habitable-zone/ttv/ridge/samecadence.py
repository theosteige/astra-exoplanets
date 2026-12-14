"""Check other registered discovery directions at exactly the same exposure clock."""
from run import *
from inspect_ranks import evaluate
from dataclasses import replace
from functools import lru_cache
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u,constants
iers.conf.auto_download=False
def vector(ra,dec):
 a,b=np.radians([ra,dec]);return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
@lru_cache(maxsize=64)
def model(sec,tref):
 t=Time(np.array([-18.,0.,18.])+tref+2457000.,format='jd',scale='tdb')
 a=(get_body_barycentric('earth',t).xyz/constants.c).to_value(u.day)
 return np.stack((a[:,1],(a[:,2]-a[:,0])*.5,(a[:,2]+a[:,0])*.5-a[:,1]))
def position(when,sec):
 tref=int(np.round(when/27.)*27)
 dt=(when-tref)/18.
 return np.array([1.,dt,dt*dt])@model(sec,tref)
def build(source):
 info=defaultdict(list);ids={}
 for st in permitted()[1]:
  g=st['source_id'];q=obj(st);unit=vector(q.ra,q.dec);idx=int(st['rank'])
  ids[idx]=(q,unit)
  for sect in curves(st,source,clean=False):
   if s.mad(sect.y)>sect.sig*2.2:continue
   info[sect.sec,sect.cam].append((idx,unit,sect,s.packed(s.data_for([sect]))))
 return info,ids
def estimates(z):
 if not z:return dict(n=0)
 a=np.array(z);v=np.clip(a,-3.5,3.5)
 return dict(n=len(a),median=float(np.median(a)),metaz=float(np.sum(v)/np.sqrt(len(a))),same=int(np.sum(a>2.5)),opposite=int(np.sum(a<-2.5)),low=float(min(a)),high=float(max(a)))
def event(refs,ids,rank,sec,cam,ccd,epoch,h,ing,sg):
 q,u0=ids[rank];v=position(epoch,sec);out=[]
 for idx,u1,c,packed in refs.get((sec,cam),[]):
  if idx==rank:continue
  offset=float((u1-u0)@v);other=epoch+offset
  if not c.time[0]<other<c.time[-1]:continue
  a,b,_=s.phases(packed,np.array([other]),90.,h,ing,sg)[0]
  if not b>0:continue
  out.append([idx,c.ccd,float(a/np.sqrt(b)),offset*86400.])
 all=estimates([e[2]for e in out])
 sub=estimates([e[2]for e in out if e[1]==ccd])
 return dict(sec=sec,cam=cam,ccd=ccd,epoch=epoch,all=all,sameccd=sub,measurements=out)
def compare_event(z):
 return any(v['n']>=5 and(abs(v['metaz'])>=3.45 or max(v['same'],v['opposite'])>=max(3,v['n']*.22))for v in (z['all'],z['sameccd']))
def test(st,t,refs,ids,camera):
 rank=int(st['rank']);sg=t['sign']
 out=[];survive=[]
 for e in t['events']:
  sec=int(e[0]);cm,det=camera[sec]
  y=event(refs,ids,rank,sec,cm,det,e[2],t['dur'],t['ing'],sg)
  y['blocked']=compare_event(y);y['z']=e[5]/np.sqrt(e[6])
  out.append(y)
  if not y['blocked']:survive.append(e)
 adj=s.total(np.array(survive))
 return dict(rank=rank,sign=sg,index=t['index'],period=t['period'],inquiry=out,clean=adj)
def run_all():
 refs,ids=build(D/'discovery')
 dest=D/'local';dest.mkdir(exist_ok=True)
 for st in permitted()[1]:
  g=st['source_id'];a=loadgz(D/'searches'/(g+'.json.gz'))
  cameras={int(v['sec']):(int(v['cam']),int(v['ccd']))for v in permitted()[2][g]}
  res=[]
  for t in a['fits']:
   y=evaluate(st,t)
   if t['n']>=3 and t['nsec']>=2 and t['rp']<=2.65 and t['adjusted']>=5.40 and t['adjdrop']>3.25 and t['adjsec']>=2.1 and t['short']<5. and t['secondary']<4.5:
    b=test(st,t,refs,ids,cameras);res.append(b)
    if y['merit']>5.85 and y['flags']=='-':
     print(st['rank'],t['sign'],t['index'],round(t['period'],4),round(y['merit'],3),t['n'],len([v for v in b['inquiry']if v['all']['n']>=5]),b['clean']['n'],round(b['clean']['z']/t['scale'],2),flush=True)
  savegz(dest/(g+'.json.gz'),res)
if __name__=='__main__':run_all()
