"""Quantify trial-wise nuisance sensitivity, paired rotations and chance overlaps with the USP clock."""
from checkpoint import *
from scan import inspect
from efficiency import gate
K=usp.STAR
def cover(data,u):
 # Compare the retained squared profile before and after the strict USP mask, integrating actual availability.
 all_t=np.concatenate([v[1]for v in data])
 off=abs(residual(all_t,usp.P,usp.E))>usp.WIN
 def one(epoch):
  total=used=0.;count=0;hard=0
  for c in centers(dict(u,E=epoch)):
   i,j=np.searchsorted(all_t,[c-.51*(u['d']+LC),c+.51*(u['d']+LC)])
   if i==j:continue
   h=shape(all_t[i:j]-c,u['d']);b=h*h
   if np.sum(b)<.28*u['d']/LC:continue
   count+=1;hard+=int(np.sum(b[off[i:j]])>=.20*u['d']/LC)
   total+=np.sum(b);used+=np.sum(b[off[i:j]])
  return count,hard,used/total if total else 0.
 n,nh,f=one(u['E']);draw=[]
 # Out-of-transit translates need the same period and a comparable event count.
 for du in ((np.arange(768)+.5)/768.-.5)*u['P']:
  if abs(du)<4.*u['d']:continue
  m,mh,fx=one(u['E']+du)
  if m>=max(3,n-2)and abs(m-n)<=2:draw.append(fx)
 return dict(n=n,kept=nh,fraction=f,control_shifts=len(draw),percentile=(np.sum(np.asarray(draw)<=f)+1.)/(len(draw)+1.),distribution=np.quantile(draw,[.05,.5,.95]).tolist()if draw else [])
def fitall(root,reference):
 unit=[];pars=[];r=allocation()[0][K]
 for name,inj,nu in [('discovery',None,None)]+[(f'{x["Rp"]}_{y}',(x,y),None)for x in load(BASE/'injection_plan.json')['plans']if int(x['KIC'])==K for y in (1,-1)]+[(f'null{i:02d}',None,i)for i in range(12)]:
  if nu is not None:inspect(K,r,root,null=nu)
  res={};report=[]
  a=prepare(K,root/'derived',injection=inj,report=report,null=nu)
  hard=wide_data(K,root,injection=inj,null=nu)
  if inj:
   targets=[('truth',dict(inj[0],sign=inj[1]))]
  else:
   v=load(root/('scan' if nu is None else name)/f'{K}.json')
   targets=[(z,v[z][0])for z in ['linear_dip','linear_bright']if v[z]]
   if nu is None:
    targets+=[(z['key'],v[z['group']][int(z['idx'])])for z in reference if int(z['KIC'])==K]
  series=[prepare(K,root/'derived',injection=inj,config=c,null=nu)for c in usp.CORNERS]
  for label,u in targets:
   main=measure(observations(a,u));strict=hardfit(hard,K,u)
   vary=[measure(observations(arr,u))for arr in series]
   robust=lambda v:float(v.get('nominal',0.))
   zs=[robust(t)for t in vary]
   stress=min(zs);mx=max(zs)
   pass_extra=stress>=4.8 and min(float(v.get('sap_z',0.))for v in vary)>=4.25 and len(zs)==16 and strict.get('events',0)>=3
   unit.append(dict(source=name,peak=label,sign=u['sign'],period=u['P'],rank=u.get('rank'),z=robust(main),zmin=stress,zmax=mx,hard_n=strict['events'],hard_z=robust(strict),hard_sap=strict.get('sap_z',0.),extra_gate=pass_extra))
   res[label]=dict(period=u['P'],sign=u['sign'],coverage=cover(a,u),primary=main,stress=strict,uncertainty=vary)
  pars.append(dict(name=name,report=report,tests=res))
 save(root/'usp_records.csv',unit)
 (root/'usp_detail.json.gz').write_bytes(gzip.compress(json.dumps(pars,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 print('USP fits',len(pars),'trials',len(unit),'dyads',[(r['source'],round(r['z'],2),round(r['zmin'],2),round(r['hard_z'],2))for r in unit if not r['source'].startswith('null')][:12])
 print('Controls by sign',[(s,len(x),round(min(x),2),round(max(x),2))for s in (1,-1)for x in [[v['z']for v in unit if v['source'].startswith('null')and v['sign']==s]]])
def run(root):
 r=rows(root/'evidence_stress.csv');fitall(root,r)
 q={v['peak']:v for v in rows(root/'usp_records.csv')if v['source']=='discovery'}
 flagged=[];neighbor=load(BASE/'near_archive.json')['identified']
 for row in r:
  k=int(row['KIC']);u=row['key'];P=float(row['P'])
  extra=k!=K or q[u]['extra_gate']=='True'
  hits=[]
  for t in neighbor:
   if int(t['host'])!=k:continue
   pp=t.get('period')or t.get('transit_period')
   if t['kind']=='known_system':pp=4.8854892
   if pp:
    ratio=max(P/pp,pp/P)
    if abs(ratio-round(ratio))*min(P,pp)<=max(.13,float(row['d'])):hits.append(float(pp))
  flagged.append(dict(key=u,KIC=k,P=P,sign=row['sign'],ordinary=row['gate'],usp_extra=int(extra),environment=' '.join(map(str,hits)),eligible=int(row['gate']=='True'and extra)))
 if flagged:save(root/'decisions.csv',flagged)
 else:(root/'decisions.csv').write_text('key,KIC,P,sign,ordinary,usp_extra,environment,eligible\n')
 print('Qualified for additional prior review',[(v['key'],v['P'])for v in flagged if v['eligible']])
if __name__=='__main__':run(BASE)
