"""Detector risk on the public quarter calendar only. No observation or header reader."""
from identity import *
from placement import project
import numpy as np
from collections import defaultdict
def point(a,t):
 dt=(t-float(a['ref_epoch']))/1000.;d=float(a['dec'])
 return float(a['ra'])+dt*float(a['pmra']or 0.)/3600./math.cos(math.radians(d)),d+dt*float(a['pmdec']or 0.)/3600.
def screen():
 limit()
 coords=load(D/'cones3.json');pairs=read(D/'pairs.csv');elig={r['KIC']:r for r in read(D/'screen.csv')}
 peer={(r['primary'],r['peer']):r for r in read(D/'intervening.csv')}
 native={r['KIC']:r for r in read(D/'receipt.csv')}
 field=defaultdict(list)
 for z in read(D/'field.csv'):
  if z['KIC'] and z['host']!=z['KIC']:field[z['host'],z['KIC']].append(z)
 parent={v['KIC']:v for v in read(I/'eligibility.csv.gz')}
 table=np.loadtxt(D/'static/corners.txt',skiprows=4);events=[];checks=[];output=[];final=[]
 for v in pairs:
  k=v['KIC'];a=coords[k][0];dt,ht=nums(v['train']),nums(v['test']);allq=dt|ht
  bad=elig[k]['preflight'].split();prior=set();marks={};summ={}
  if native[k]['absent']:bad.append('incomplete-D')
  if float(native[k]['min_crowd'])<.78:bad.append('crowding')
  assert set(v['intervening'].split())=={m for l,m in peer if l==k}
  keyset=set()
  for owner,sep,kp,occupy,floor in json.loads(parent[k]['neighbors']):
   hit={i for i,t in enumerate(occupy,1)if t=='1'}&allq
   if not hit:continue
   matches=field[k,owner]
   unique=len(matches)==1 and matches[0]['nmatch']=='1'and bool(matches[0]['pmra'] and matches[0]['pmdec'])and float(matches[0]['ks_sep'])<=.5
   lo=min(float(sep),float(matches[0]['sep_min'])-1.)if unique else float(sep)-20.
   narrow=lo<=125.
   if narrow:
    if not unique or lo<=70. or float(kp)<11.5:bad.append('peer-identity')
    if unique:
     w=matches[0]
     u=next(s for s in coords[k]if s['source_id']==w['GaiaDR3'])
     for q in sorted(hit):
      roll=(q-1)%4;yr=2009.39+.244*(q-1);fr=project(table,a,roll)[0]
      x,y=point(a,yr);xx,yy=point(u,yr)
      dx,dy=np.array([(xx-x)*math.cos(math.radians(.5*(y+yy))),yy-y])*3600.@fr
      marks.setdefault(q,[]).append(abs(dx));keyset.add((owner,q));keyset.add((k,q))
      events.append(dict(KIC=k,peer=owner,quarter=q,role='D'if q in dt else 'H',delta_col=dx,delta_row=dy,sky_limit=lo,warning=int(abs(dx)<=16.)))
    prior.add(owner)
   checks.append(dict(KIC=k,peer=owner,prior_sep=sep,reliable=int(unique),lower=lo,quarter=packed(hit),review=int(narrow),source=' '.join(m['GaiaDR3']for m in matches)))
  for (j,owner),ys in field.items():
   if j==k and any(float(p['sep_min'])<=125. and set(q for q,b in enumerate(p['quarters'],1)if b=='1')&allq for p in ys)and owner not in prior:bad.append('additional-peer')
  for lower in [12,14,16]:
   omit={q for q,r in marks.items()if min(r)<=lower};d=dt-omit;h=ht-omit
   summ.update({'D'+str(lower):len(d),'H'+str(lower):len(h),'drop'+str(lower):packed(omit)})
  if summ['D12']<8 or summ['H12']<3:bad.append('low-geometry-power')
  problems=' '.join(dict.fromkeys(bad))
  output.append(dict(KIC=k,rank=v['rank'],keep=int(not bad),problems=problems,D=len(dt),H=len(ht),peers=packed(prior),objects=len(keyset),**summ))
  if not bad:final.append({q:elig[k][q]for q in ['KIC','TIC','GaiaDR3','tm','ra','dec','lo','hi','TESS_prior']})
 write(D/'owners.csv',checks);write(D/'projected.csv',events);write(D/'outcomes.csv',output)
 if final:write(D/'primary.csv',final)
 print('provisional',len(final),Counter(w for r in output for w in r['problems'].split()))
 for x in output:
  if elig[x['KIC']]['ranked']=='1':print(x['KIC'],x['problems'],x['D12'],x['H12'],x['D16'],x['H16'])
if __name__=='__main__':screen()
