"""From static aliases and guarded discovery inventory only."""
from selection import *
import shutil
def visits(st):
 g=int(st['source_id']);a=read(S/'ffi/train'/f'{g}.json');p=S/'ffi/train'/f'{g}.npz'
 assert a['source_id']==g and digest(p)==a['extraction_sha256']
 source=D/'controls';source.mkdir(exist_ok=True)
 for z in [p,p.with_suffix('.json')]:
  if not (source/z.name).exists():shutil.copyfile(z,source/z.name)
  assert digest(source/z.name)==digest(z)
 return {k:dict(sha256=t['sha256'],camera=t['header']['CAMERA'],ccd=t['header']['CCD'])for k,t in a['sectors'].items()}
def controls():
 a=table(S/'ffi/cohort.csv')[:6]
 q={r['pl_name']:r for r in table(OLD/'results/ps_compact.csv')if r['pl_name']in {s['control']for s in a}}
 assert len(q)==6
 items=[]
 for s in a:
  p=q[s['control']];data={k:s[k]for k in 'source_id ra dec pmra pmdec name_2mass tmag rad mass teff lum p_venus p_mars'.split()}
  items.append(dict(name=s['control'],tic=p['tic'],star=data,P=float(p['pl_orbper']),E=float(p['pl_tranmid'])-2457000.,hours=float(p['pl_trandur']),visits=visits(s)))
 write(D/'controls/index.json',items)
 print('Retrospective six hosts',sum(len(v['visits'])for v in items),flush=True)
def select():
 tab=pd.read_csv(D/'clean.csv',dtype={'source_id':'int64','gaia2':'int64','name_2mass':str})
 raw=pd.read_csv(H/'visits.csv.gz')
 guard=read(D/'guard_extra.json');n=len(guard['nearest'])
 guard['positions']=n
 assert not (D/'allocation.json').exists()
 assert len(tab)>=200
 # Demand 315 arcsec for early TGLC. Every discovery visit uses these products only.
 a=use(tab);seps=[]
 selected=[];skips=[]
 for j,r in enumerate(tab.itertuples()):
  if r.early<2 or r.middle>0 or r.reserves<2 or r.teff<2600 or min(r.extra,r.guard)<=315.0:continue
  if selected and dist(a[j:j+1],a[selected])[0]<=325:skips.append(r.priority);continue
  selected.append(j)
  if len(selected)==200:break
 assert len(selected)==200
 d=tab.iloc[selected].copy().reset_index(drop=True)
 d['rank']=np.arange(1,201)
 d['tier']=np.where(d.group=='short','2min_listing','FFI_only')
 d['dn']=d.early.astype(int);d['hn']=(d.total-d.early).astype(int)
 d['refper']=d.p_venus*1.32
 d['rocky_joint']=(d.sn16>=7.)&(d.snTest16>=5.);d['small_joint']=(d.sn24>=7.)&(d.snTest24>=5.)
 geom=use(d)
 d['mutual']=np.minimum.reduce([cKDTree(xyz(geom,y)).query(xyz(geom,y),k=2)[0][:,1]*206264.806 for y in (-16.,0.,5.,11.)])
 d['short_sectors']=[' '.join(str(v)for v in guard['past_short'].get(str(t),[]))for t in d.tic]
 x=raw[raw.source_id.isin(d.source_id)].merge(d[['rank','source_id','tic','dn']],on='source_id',validate='m:1').sort_values(['rank','sec'])
 x['role']=np.where(x.groupby('rank').cumcount()<x.dn,'discovery','reserve')
 x['archive']=np.where(x.role=='discovery','TGLC','sealed')
 assert (x.loc[x.role=='discovery','sec']<=55).all()
 x['listed2']=[int(s)in guard['past_short'].get(str(v),[])for v,s in zip(x.tic,x.sec)]
 print('Summary',d.groupby('tier')[['dn','hn','rocky_joint','small_joint']].sum().to_string(),d.groupby('tier').size().to_dict())
 print('Totals',len(d),len(x),int(d.n111.sum()),int(d.dn.sum()),int(d.hn.sum()),d[['mutual','extra','guard']].min().to_dict(),skips)
 print('Spans',int((d.dn>=3).sum()),sum(d.sCVZ),sum(d.rad<=.25),sum(d.nL>0),sum(d.n111>0),sum((x.role=='reserve')&(x.sec>=97)),float(d.nominal.sum()))
 print('Previously listed',d.loc[d.tier=='2min_listing',['rank','tic','name_2mass','short_sectors','dn','hn','sn16','snTest16']].to_string(index=False))
 print('Rocky',d.loc[d.rocky_joint,['rank','tic','name_2mass','dn','hn','sn16','snTest16']].to_string(index=False))
 d.to_csv(D/'roster.csv',index=False,float_format='%.12g')
 x[['rank','source_id','tic','sec','cam','ccd','col','row','role','archive','listed2']].to_csv(D/'roles.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
 headers={'PROJECT/ttv/horizons/'+name:digest(H/name)for name in ('forecast.py','census.py','stars.csv.gz','visits.csv.gz','proposal.csv.gz','sources.json')}
 headers.update({tag(p):digest(p)for p in [S/'ffi2/metadata/prior_mask.npz',S/'ffi2/metadata/prior_mask.json',S/'ffi/frontier_proposal.json',A/'power.py',A/'screen.py',A/'roster.csv',A/'mirror/all_guard.csv',A/'mirror/verified.json',A/'potential.csv',A/'mirror/return19.json']})
 write(D/'provenance.json',dict(lineage=headers,alias_hashes={p.name:digest(p)for p in sorted((D/'aliases').glob('*.json'))},skips=skips))
 if not(D/'inherited.json').exists():shutil.copyfile(H/'sources.json',D/'inherited.json')
 assert digest(H/'sources.json')==digest(D/'inherited.json')
if __name__=='__main__':
 controls();select()
