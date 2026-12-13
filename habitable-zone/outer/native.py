"""Re-evaluate shortlisted clocks using native, full-resolution discovery visits only."""
from triage import *
def readseq(tic,mode,raw):
 # Both cohorts must now use identical native discovery data or be skipped.
 seq=search.load(tic,'archive',0.,raw)
 assert set(seq)<=search.info()[1][tic]
 return seq

def scale_sap(z,crowd):
 # SAP_FLUX is diluted. Express its fractional flux and per-cadence noise in the
 # same units as the target alone under the catalog CROWDSAP hypothesis.
 if crowd is None or not np.isfinite(crowd) or not .01<crowd<=1.:return z
 t,y,dt,wn=z
 return t,y/crowd,dt,wn/crowd
def correct(tic,seq):
 out={}
 for sec,z in seq.items():
  f=Path('observations')/str(tic)/f'{sec:03d}.json'
  if not f.exists():f=Path('supplemental')/str(tic)/f'{sec:03d}.json'
  if not f.exists():f=Path('tglc_data')/str(tic)/f'{sec:03d}.json'
  m=json.loads(f.read_bytes())
  assert m['tic']==tic and m['sector']==sec
  out[sec]=scale_sap(z,m.get('crowd'))
 return out
def run():
 a=pd.read_csv('screen.csv')
 a=a[(a.zc>4.0)&(a.leave>2.9)&(a.rr<2.9)&((a.ntest>0)|(a.gp_score>5.35))]
 d=[];st=time.monotonic()
 for j,(tic,g) in enumerate(a.groupby('tic',sort=False)):
  mode=g['mode'].iloc[0]
  if mode=='cache':
   seq,raw=[readseq(tic,mode,v)for v in [False,True]]
   if set(seq)!=search.info()[1][tic]:
    print('missing native discovery visits',tic,len(seq),len(search.info()[1][tic]),flush=True)
    continue
  else:raw=search.load(tic,mode,0.,True)
  corr=correct(tic,raw)
  for row in g.itertuples(index=False):
   if mode=='cache':
    r=assess(seq,row);rr=assess(raw,row)
    if not r:continue
    z=dict(row._asdict(),**r,rawzc=rr.get('zc',np.nan),rawdl=rr.get('dln_fixed',np.nan),rawdrop=rr.get('leave',np.nan),rawdep=rr.get('depthgp',np.nan),rawdetails=rr.get('details',''))
   else:z=row._asdict()
   cc=assess(corr,row)
   z.update(sap_z=cc.get('zc',np.nan),sap_dl=cc.get('dln_fixed',np.nan),sap_leave=cc.get('leave',np.nan),sap_depth=cc.get('depthgp',np.nan))
   d.append(z)
   if j<4:print(tic,round(row.p,5),'n',z['nvis'],'z GP',round(z['zc'],3),'sap',round(z['rawzc'],3),'drop',round(z['leave'],3),'dln',round(z['dln_fixed'],3),'elapsed',round(time.monotonic()-st,2),flush=True)
  if j%50==0:print('read',j,'records',len(d),round(time.monotonic()-st,2),flush=True)
 b=pd.DataFrame(d)
 b['rr']=109.08*b.R*np.sqrt(b.depthgp*1.e-6)
 b['rank_native']=.50*b.zc+.34*b.leave+.16*b.rawzc.fillna(0.)+.10*b.margin.clip(-3,2)-.4*(b.side<.20)-.4*(b.nvis<3)-.5*(b.cover<.82)-.7*(b.rr>2.55)
 b=b.sort_values('rank_native',ascending=False)
 b.to_csv('native.csv',index=False)
 print('Good',b[(b.zc>6)&(b.leave>4)].groupby(['mode','sign']).size().to_dict())
 print(b[(b.ntest>0)&(b.sign>0)].drop_duplicates('tic').head(12)['tic host p ntest nvis hours z zc rawzc leave rr flux rank_native'.split()].round(3).to_string(index=False))
if __name__=='__main__':run()
