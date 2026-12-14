"""Seal the additional single-KOI roster and pre-screen metadata only."""
from single_prior import *
S=Path('singles')
def baseline():
 q=prepare()
 assert len(q)==32 and q.KIC.is_unique
 prior=load(Q/'local_archive.json');aka=load(Q/'alias.json');records={}
 for n,z in aka.items():
  p=Q/f'comm/{n}.json';m=load(str(p)+'.meta.json');assert m['sha256']==digest(p)
  x=load(p)
  assert str(x['basic_info']['tic_id'])==z['tic']
  r0=q[q.num==int(n)].iloc[0];per=r0.koi_period
  flags=[f for f in x.get('files',[]) if re.search(r'additional|second planet|perturber|non.?transit|new planet|ttv|timing var|exomoon|independent|companion orbit',str(f.get('fdesc',''))+' '+str(f.get('fname','')),re.I)]
  match=[(v.get('name'),v['per'])for v in x.get('planet_parameters',[])if v.get('per')]
  assert not x['tois'] and not x['ctois']
  assert all(abs(float(v)/per-1)<.01 for k,v in match)
  assert not flags
  parts={k:load(Q/f'lit/{n}.{k}.json')for k in ['arxiv','zenodo','datacite']}
  assert all(u['status']in ('none','titles')for u in parts.values())
  tags=sorted(set([str(f['ftag'])for f in x.get('files',[])if f.get('ftag')]))
  obs=dict(star_names=x['basic_info']['star_names'],tois=0,ctois=0,reported_periods=match,n_files=len(x.get('files',[])),tags=tags,description_title_term_hits=len(flags),receipt=m)
  records[n]=dict(identifiers=z,exofop=obs,bibliography=parts,dr25_periods=prior['dr25_tce'][n],exact_hits=prior['hits'][n])
 q=q.copy()
 q['role']=np.where(q.num.eq(3263),'false-positive risk control','science')
 q['TIC']=[aka[str(v)]['tic']for v in q.num];q['Gaia']=[aka[str(v)]['gaia']for v in q.num]
 q['tess_only_overlap']=q[['tess','tess_only']].min(axis=1)<315.
 q['screen_alert']=np.select([q.num==2626,q.num==3010,q.num==3263],['Skydex exobelt limits on known b only','additional DR25 TCE at 1.34525 d','high published FP risk, not eligible'],default='')
 q.to_csv(S/'roster.csv',index=False,float_format='%.12g')
 obj=dict(status='Early alias and file-index check. Individual uploads are not inspected. No exhaustive novelty clearance.',source_metadata=prior['sources'],dr25=prior['dr25_receipt'],records=records)
 save(S/'prior.json',obj)
 return q
def seal():
 assert not(S/'allocation.json').exists() and not(S/'train').exists()
 q=baseline()
 candidates=pd.read_csv(S/'roster.csv')
 assert (candidates.other>315).all()and(candidates.kepler>60).all()and(candidates.earlier_ttv>180).all()and not candidates.old_kic.any()
 assert not set(candidates.KIC)&set(pd.read_csv('sample.csv').KIC)
 names=sorted(f'{k:.2f}'for k in q.KOI)
 assert not set(names)&set(load('split.json')['allowed'])
 seals={name:digest(S/name)for name in ['PLAN.md','discovery.py','roster.csv','prior.json']}
 links=['single_scan.py','single_controls.json','single_capacity.py','single_irac.py','proposal/capacity.csv','proposal/irac_metadata.csv','proposal/observatories.json','proposal/directory.json','proposal/guards.json','proposal/singles.csv','proposal/alias.json','proposal/local_archive.json','proposal/tic.json','single_feasibility.py','single_prior.py','single_catalog.py','single_literature.py','single_seal.py','sample.csv','split.json','catalogs.py','census.py','metadata.py','metadata/holczer2.tsv','metadata/kane2.tsv']
 guard=load(Q/'guards.json')
 for p,v in guard.items():assert digest(p)==v['sha256'],p
 rec=dict(utc=utc(),scope='Kepler only, chronological single-KOI extension. Public aggregate metadata only inspected in these 32 directions. No new timing events or light curves.',source='J/ApJS/225/9/table3',offset=2454900,discovery='<1090',reserve='>=1090',allowed=names,batches=[names[i:i+8]for i in range(0,len(names),8)],sealed=seals,inputs={n:digest(n)for n in links},kepler_guards=guard,sources=load('split.json')['sources'])
 save(S/'allocation.json',rec);(S/'allocation.sha256').write_text(digest(S/'allocation.json')+'  allocation.json\n')
 print('Sealed',digest(S/'allocation.json'),rec['utc'],len(names))
if __name__=='__main__':seal()
