"""Build nearby-star candidate metadata. Never reads a photometric exposure.

The public source table snapshots and the other searches' guarded astrometric
distances are independent of this survey's light curves. The post-crossmatch
metadata tables are frozen so that the search can be repeated without access
to any of the other projects' folders. See design/nearby/sources.json.
"""
from pathlib import Path
import csv, io, json, math, os, sys
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from acquire import D,A,sha,write,stamp
from latek_candidates import guard_catalogs,sph
from public_index import ids,snapshots
from collections import defaultdict
N=D/'nearby'
METH={220299065,247262221,212104761,251359903,229071127,249361480,204574070,204806561,233488533}
def pin(p,b):
 if p.is_file():
  if p.read_bytes()!=b:raise ValueError(str(p)+' changed')
 else:write(p,b)
def save(p,x):
 pin(N/p,x.to_csv(index=False,lineterminator='\n',float_format='%.14g').encode())
def prior_hits(rows,reference,trees):
 active=defaultdict(set);sources=[]
 for name,p,url in snapshots(reference,trees):
  b=p.read_bytes();sources.append(dict(name=name,url=url,sha256=sha(b)))
  for k in ids(name,b.decode()):active[k].add(name)
 def match(r):
  return ' '.join(sorted(active['epic',str(r.epic)]|active['tic',str(r.tid)]|active['gaia',str(r.Gaia)]))
 return [match(r) for r in rows.itertuples()],sources

def potential(g,tracks):
 # Exclude every ambiguous 2MASS identifier before stellar cuts.
 g=g[g.name_2mass.notna()].drop_duplicates('name_2mass',keep=False).copy()
 g['mk']=g.k_m_2mass+5*np.log10(g.parallax/100)
 x=g['color']=g.phot_bp_mean_mag-g.phot_rp_mean_mag
 g['tmag']=g.phot_g_mean_mag-.00522555*x**3+.0891337*x**2-.633923*x+.0324473
 k=g.mk;g['rad']=1.9515-.3520*k+.01680*k*k
 g['mass']=10**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
 g['teff']=np.interp(k,[q[0]for q in tracks],[q[1]for q in tracks]);g['lum']=g.rad**2*(g.teff/5772.)**4
 g=g[g.mk.between(4.68,10.16)&g.rad.between(.075,.595)&(g.color>1.55)&(g.ruwe<1.4)&(g.gcns_prob>.8)&(g.wd_prob<.1)&(g.ipd_frac_multi_peak<=2)].copy()
 g['tm_name']='2MASS J'+g.name_2mass.astype(str)
 a=pd.read_csv(A/'nasa_k2.csv',low_memory=False,dtype={'epic_number':str})
 a=a[a.epic_number.str.fullmatch('[0-9]{9}')&a.k2_campaign_str.isin([1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,17,18])].copy()
 a['epic']=a.epic_number.astype(str);a['camp']=a.k2_campaign_str.astype(int)
 a=a.drop_duplicates(['epic','camp']);m=a.merge(g,on='tm_name',validate='many_to_one')
 m['camps']=m.groupby('epic').camp.transform(lambda y:' '.join(map(str,sorted(set(y)))))
 m=m.drop_duplicates('epic').drop_duplicates('source_id',keep=False)
 tic=pd.read_csv(A/'k2ticxmatch_20210831.csv.gz',usecols=['tid','epic','ra','dec'],dtype={'tid':str,'epic':str},keep_default_na=False)
 tic=tic[tic.tid.str.isdigit()&tic.epic.str.isdigit()].drop_duplicates('epic',keep=False)
 m=m.merge(tic,on='epic',how='inner',suffixes=('','_tic')).drop_duplicates('tid',keep=False)
 m['Gaia']=m.source_id.astype(str)
 u=np.cos(np.deg2rad(m.dec))*(pd.to_numeric(m.ra_tic,errors='coerce')-m.ra)*3600;v=(pd.to_numeric(m.dec_tic,errors='coerce')-m.dec)*3600
 m['sep_pm']=np.minimum.reduce([np.hypot(u-yr*m.pmra/1000,v-yr*m.pmdec/1000)for yr in [-16.,-.5,0.,4.,10.]])
 m=m.sort_values('epic').reset_index(drop=True)
 cols='epic tid Gaia tm_name ra dec pmra pmdec ra_tic dec_tic sep_pm camps k2_kepmag parallax parallax_error phot_g_mean_mag color k_m_2mass k_msig_2mass ruwe ipd_frac_multi_peak gcns_prob wd_prob mk rad mass teff lum tmag'.split()
 return m[cols]
def guard(m,y,cols,limit,years=(0,)):
 a,b,c,u,v=cols;dup=np.zeros(len(m),bool)
 for i,k in zip([a,b,c],['epic','tid','Gaia']):
  if i:dup|=m[k].isin(set(y[i].astype(str).values)-{'','nan','None'}).to_numpy()
 for i in (u,v):y[i]=pd.to_numeric(y[i],errors='coerce')
 y=y[np.isfinite(y[u])&np.isfinite(y[v])]
 tree=cKDTree(sph(y,u,v));sep=np.full(len(m),np.inf)
 for offset in years:
  q=m[['ra','dec']].copy()
  q['ra']+=offset*m.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(m.dec)));q['dec']+=offset*m.pmdec.fillna(0.)/3.6e6
  dist,_=tree.query(sph(q,'ra','dec'),workers=1)
  sep=np.minimum(sep,np.rad2deg(2*np.arcsin(np.clip(dist/2.,0,1)))*3600)
 return np.round(sep,3),dup,dup|(sep<limit)
def build(pre,par):
 import pyarrow as pa
 pa.set_cpu_count(1);pa.set_io_thread_count(1)
 data=pre.parent/'data';src={}
 path=data/'derived/gcns.parquet';catalog=data/'raw/infrared'
 src['gcns']=[json.loads((catalog/f'gcns_{i}.json').read_text())for i in range(4)]
 src['gcns_derived_sha256']=sha(path.read_bytes())
 g=pd.read_parquet(path,columns='source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak gcns_prob wd_prob name_2mass j_m_2mass k_m_2mass k_msig_2mass'.split())
 seq=par/'ffi/mamajek.txt'
 tracks=[[float(t[22]),float(t[1])]for t in (r.split() for r in seq.read_text().splitlines()if r.startswith('M'))if len(t)>=30 and t[0].endswith('V')]
 src['temperature']=dict(name='Mamajek dwarf sequence 2022-04-16',url='https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt',sha256=sha(seq.read_bytes()),MK_Teff=tracks)
 src['k2']={k:v for k,v in json.loads((D/'split.json').read_text())['sources'].items() if k in ['nasa_k2.csv','k2ticxmatch_20210831.csv.gz','k2pandc.csv']}
 m=potential(g,tracks);save('potential.csv',m)
 audit=m[['epic']].copy();audit['MEarth_match']=m.epic.astype(int).isin(METH)
 src['MEarth_metadata']='https://lweb.cfa.harvard.edu/MEarth/DR11/'
 audit['public_index'],src['index']=prior_hits(m,pre/'ref',par/'refs')
 hist=pd.read_csv(A/'k2pandc.csv',usecols=['epic_hostname'])
 audit['k2_host']=m.epic.isin(set(hist.epic_hostname.str.extract(r'(\d{9})')[0]))
 mask=audit.k2_host|(audit.public_index!='')|(~(m.sep_pm<3.))
 assignments=list(guard_catalogs(par,[par/'ffi2/roster.csv']))
 assignments.extend([('lateK',D/'latek/sample.csv',105.,('epic','tid','Gaia','ra','dec')),('controls',Path('findings/secondary/211904757/controls/members.csv'),105.,('epic',None,None,'ra','dec'))])
 src['guards']={}
 for name,path,lim,cols in assignments:
  y=pd.read_csv(path,dtype=str,usecols=[k for k in cols if k],keep_default_na=False)
  sep,dup,bad=guard(m,y,cols,lim,(-16.,0.,4.,10.))
  audit[name+'_arcsec']=sep;audit[name+'_ID']=dup;mask|=bad
  src['guards'][name]=dict(limit=lim,n=len(y),sha256=sha(path.read_bytes()))
 path=pre/'results/ps_compact.csv';ps=pd.read_csv(path,dtype=str,keep_default_na=False)
 ps['gaia']=ps.gaia_dr3_id.str.split().str[-1]
 sep,dup,bad=guard(m,ps,(None,'tic','gaia','ra','dec'),75.,(-16.,0.,4.,10.))
 audit['PS_arcsec']=sep;audit['PS_ID']=dup;mask|=bad
 src['guards']['Planet_hosts']=dict(limit=75.,n=len(ps),sha256=sha(path.read_bytes()))
 # This check uses only artifact basenames and public target positions, never a measured value.
 path=pre/'data/index/targets.parquet';tg=pd.read_parquet(path,columns=['tic','ra','dec']).dropna()
 used=set()
 for key in ['prep','lc','dv','tpf','focused','sparse']:
  used|={x.stem for x in (pre/'data'/key).iterdir() if x.stem.isdigit()}
 y=tg[tg.tic.astype(str).isin(used)].copy()
 sep,dup,bad=guard(m,y,(None,'tic',None,'ra','dec'),300.,(0.,4.,10.))
 dup|=m.tid.isin(used).to_numpy();mask|=bad|dup
 audit['prior_arcsec']=sep;audit['prior_ID']=dup
 src['guards']['prior']=dict(limit=300.,n=len(y),n_ids=len(used),id_sha256=sha(('\n'.join(sorted(used))+'\n').encode()),position_catalog_sha256=sha(path.read_bytes()))
 audit['excluded']=mask;save('guards.csv',audit)
 pin(N/'sources.json',(json.dumps(src,indent=2)+'\n').encode())
 print('GCNS',len(g),'initial',len(m),'remaining',int((~mask).sum()),'MEarth',sum((~mask)&audit.MEarth_match),'repeated',sum((~mask)&m.camps.str.contains(' ')),flush=True)
if __name__=='__main__':build(Path(sys.argv[1]),Path(sys.argv[2]))
