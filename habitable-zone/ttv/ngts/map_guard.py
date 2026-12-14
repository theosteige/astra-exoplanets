"""Geometric guards for corrected lookup labels and all unresolved directions."""
from recovery import *
from scipy.spatial import cKDTree
def actual():
 rows=[r for r in all_probes()if r['match']]
 assert len({r['index']for r in rows})==len({r['label']for r in rows})==len(rows)==74
 plans={(j['index'],j['probe']):j for p in [MIR/'probes.json',*sorted(MIR.glob('inc?.json'))]for j in load(p)}
 out=[];stars=table(D/'roster.csv')
 for r in sorted(rows,key=lambda x:x['index']):
  u=plans[r['index'],r['label']];st=stars[r['index']-1]
  assert u['key']==r['desired']==st['key'] and u['field']==st['field'] and r['bits']==u['required_counts'] and r['nrows']==int(st['NPTS_TOTAL'])
  out.append(dict(index=r['index'],key=u['key'],lookup=r['label'],field=u['field'],role=st['role'],offset=u.get('applied_offset',u['observed_offset']),ra=u['label_ra'],dec=u['label_dec'],expected_count=r['nrows'],bit_counts=r['bits'],flags=r['flags'],receipt=r['file']))
 return out
def xyz(a,b):
 x,y=np.deg2rad(a),np.deg2rad(b);return np.column_stack((np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)))
def pts(h):
 col=next(((a,b)for a,b in [('ra16','dec16'),('ra','dec'),('ra_deg','dec_deg'),('RA','Dec')]if a in h and b in h),None)
 if not col:return np.empty((0,4))
 a,b=col;h=h[[a,b]+[v for v in ('pmra','pmdec')if v in h]].copy().rename(columns={a:'ra',b:'dec'}).apply(pd.to_numeric,errors='coerce').dropna(subset=['ra','dec'])
 for k in ('pmra','pmdec'):
  if k not in h:h[k]=0.
 return h[['ra','dec','pmra','pmdec']].astype(float).fillna(0.).to_numpy()
def guarded():
 root=D.parent.parent;old=Path(os.environ['OLD'])
 files=dict(load(D/'guards.json')['guards']);base={'OLD':old,'CACHE':old.parent,'PROJECT':root}
 for n in ('k2/design/host_inventory/census.csv.gz','k2/design/tail19/sample.csv','ttv/side/scenes.json','ffi2/metadata/geometry.json'):
  files['PROJECT/'+n]={'sha256':digest(root/n)}
 coord=pd.read_parquet(old/'data/index/coordinates.parquet',columns=['ra','dec','tic','sector']).dropna().drop_duplicates('tic',keep='last')
 prior=load(root/'ffi2/metadata/geometry.json');ffi_ids={int(v)for a in ('prior','neighbours')for v in prior[a]};tics=set()
 for k,r in files.items():
  tag,rel=k.split('/',1);p=base[tag]/rel
  if p.suffix in ('.parquet','.txt') or rel.startswith('ttv/horizons/')or rel=='ffi2/metadata/geometry.json':continue
  assert digest(p)==r['sha256'],k
  if p.suffix=='.json':
   t=load(p);u=pd.DataFrame([q['d']for q in t]if p.name=='scenes.json'else t).astype(str)
  else:u=pd.read_csv(p,dtype=str,keep_default_na=False)
  if rel=='ffi/cohort.csv':u=u[u.source_id.astype('int64').isin(ffi_ids)]
  for col in ('TIC','tic','tid','tic_id'):
   if col in u:tics.update(int(v.split()[-1])for v in u[col].fillna('')if v.strip()and v.split()[-1].isdigit())
  yield k,pts(u)
 yield 'two_min_with_prior_tic',pts(coord[coord.tic.isin(tics)].copy())
 yield 'manual',np.array([v['coord']+[0.,0.]for v in load(D/'guards.json')['manual']])
def run():
 lab=actual();other=table(MIR/'all_guard.csv');allrows=lab+other
 t=xyz([float(v['ra'])for v in allrows],[float(v['dec'])for v in allrows])
 out={};hits=[]
 for key,loc in guarded():
  if not len(loc):continue
  a,b,u,v=loc.T
  sep=np.full(len(t),np.inf)
  for yr in (-14.,0.,5.,11.):
   x=xyz(a+yr*u/3.6e6/np.cos(np.deg2rad(b)),b+yr*v/3.6e6)
   sep=np.minimum(sep,2.*np.arcsin(cKDTree(x).query(t)[0]*.5)*206264.806248)
  out[key]=dict(count=len(loc),min_alternate=round(float(sep[len(lab):].min()),3),min_label=round(float(sep[:len(lab)].min()),3))
  for idx in np.flatnonzero(sep<315.):
   g=allrows[idx];hits.append(dict(set=key,sep=round(float(sep[idx]),2),kind='label'if idx<len(lab)else'possible',key=g.get('lookup')or g['key'],index=int(g['index'])))
 print('hits',len(hits),hits[:10])
 intention=table(D/'roster.csv');dist=2.*np.arcsin(cKDTree(t[len(lab):]).query(xyz([float(l['ra'])for l in intention],[float(l['dec'])for l in intention]))[0]/2.)*206264.806248
 nearby=[(idx+1,round(float(d),2))for idx,d in enumerate(dist)if d<315.]
 print('Near previous',nearby)
 for name,q in [('guards',dict(targets=out,hits=hits,previous_close=nearby)),('verified',lab)]:
  write(MIR/(name+'.json'),(json.dumps(q,indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':run()
