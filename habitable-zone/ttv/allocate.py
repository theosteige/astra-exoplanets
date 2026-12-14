"""Interlock for a first chronological split on published Kepler transits only."""
from census import *
CONTROLS={137:'known joint first-order pair',142:'known invisible 22.265 d Jovian',152:'chain',250:'known 7:5 pair',277:'known 7:6 pair',377:'near 2:1 nonlinear',448:'published non-transiter aliases',620:'published additional planet',806:'joint control',872:'known non-transiting perturber',1781:'published 31.51 d perturber'}
def selection():
 d=pd.read_csv(P/'all_koi.csv')
 a=d[d.clear&d['T'].between(2600,5750)&(d.R<1.06)&(d.ntimes>=6)&(d.npl>1)&(d.hz_ratio<=3.3)]
 q=a[(a['T']<=5400)|((a.ntimes>=12)&(a.SNR>10)&(a.nclocks>=2)&(a.hz_ratio<=2.75))]
 v=d[d.clear&(d.num.isin(q.num)|d.num.isin(CONTROLS))].sort_values(['KIC','KOI']).copy()
 v['role']=np.where(v.num.isin(CONTROLS),'calibration','science')
 v['reason']=v.num.map(CONTROLS).fillna('cool multi with HZ leverage')
 v['request']=v.ntimes>0
 assert set(CONTROLS)==set(v[v.role=='calibration'].num) and v.KOI.is_unique
 assert (v.kepler>60).all()and(v.other>315).all()and not v.old_kic.any()
 v['tess_guard']=v[['tess','tess_only']].min(axis=1)<315
 columns='KIC KOI num kepler_name koi_disposition role reason request ra dec tm_designation T M R L P_in P_rg P_mg P_out stellar_source RUWE Ncomp koi_period koi_time0bk koi_prad koi_insol ntimes T0 Per SNR Dur V OvRat KOIprt f_KOIprt npl nclocks kepler other tess tess_only tess_guard'.split()
 return v[columns]
if __name__=='__main__':
 if Path('split.json').exists():raise RuntimeError('Cannot replace lock')
 v=selection()
 v.to_csv('sample.csv',index=False,float_format='%.11g')
 p=readcat('ps.csv.gz'); rows=[]
 for t in v.drop_duplicates('KIC').itertuples():
  s=np.linalg.norm(xyz(p.ra,p.dec)-xyz([t.ra],[t.dec]),axis=1)*206264.806
  u=p[s<30].copy();u['sep']=s[s<30];u['KIC']=t.KIC;rows.append(u)
 pd.concat(rows).to_csv('published.csv',index=False,float_format='%.11g')
 print(v.groupby('role').agg(nhost=('KIC','nunique'),kois=('KOI','size'),clocks=('request','sum'),nt=('ntimes','sum')))
 print(v[v.role=='science'].groupby(pd.cut(v['T'],[0,4000,5000,5400,5750]),observed=False).KIC.nunique())
 files=['sample.csv','published.csv','PLAN.md','allocate.py','census.py','catalogs.py','metadata.py','catalog_gate.py','metadata/guards.json','metadata/holczer2.tsv','metadata/kane2.tsv','metadata/h3_schema.json','metadata/gate4.tsv','metadata/gate5.tsv']
 obj=dict(utc=utc(),description='Kepler mission only. Host-level metadata inspected. No individual event rows retrieved to date.',source='J/ApJS/225/9/table3',column='tn',offset=2454900,discovery='<1090',sealed='>=1090',allowed=sorted(map(lambda x:f'{x:.2f}',v[v.request].KOI)),sha256={f:digest(f) for f in files},sources={n:load(str(REFS/n)+'.meta') for n in ('ks.csv.gz','koi.csv.gz','input.tsv.gz','output.tsv.gz','ps.csv.gz')})
 save('split.json',obj)
 Path('split.sha256').write_text(digest('split.json')+'  split.json\n')
 print(digest('split.json'))
