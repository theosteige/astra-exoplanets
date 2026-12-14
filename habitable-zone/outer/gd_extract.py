"""Retrospective projection of spent velocity rows for a rejected photometric extremum. No network requests."""
from pathlib import Path
import os,json,hashlib,numpy as np,pandas as pd,pyarrow.parquet as pq
from datetime import datetime,timezone
OUT=Path('g687')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def receipt(path,msg):path.write_text(json.dumps(msg,sort_keys=True,indent=2,allow_nan=False)+'\n')
def earliest():
    s=OUT/'scope.json'
    if s.exists():raise ValueError('preserve previous scope')
    claims={'infrared':'../rv_infrared/logs/prong2a_post_seal_retrieval_log.json','infrared_results':'../rv_infrared/reports/prong2a_spirou_blind_results.csv','carmenes':'../rv_infrared/predictions/frozen_predictions_prong2a_spirou.json','cls':'../rv_coord/reports/prongF_cls_ep1_peaks.csv'}
    sp=next(t for t in json.loads(Path(claims['infrared']).read_bytes())['retrievals']if t['spirou_target']=='Gl687')
    sc=next(t for t in pd.read_csv(claims['infrared_results']).itertuples()if t.spirou_target=='Gl687')
    ca=next(t for t in json.loads(Path(claims['carmenes']).read_bytes())['predictions']if t['carmenes_id']=='J17364+683')
    cl=next(t for t in pd.read_csv(claims['cls']).itertuples()if t.CPS=='gl687')
    assert (sp['ok_headers'],int(sc.n_exp_total),int(sc.n_nights),ca['n_disc_nights'],int(cl.n_ep1),cl.split_bjd)==(432,420,205,40,63,2454548.5)
    receipt(s,dict(at=datetime.now(timezone.utc).isoformat(),mode='Retrospective. Earlier scored rows only. No discovery eligibility, confirmation, precision mass or independent test.',code=digest(__file__),scope={'SPIRou':'Only Gl687 432 retrieved headers in Prong2A. Reproduce 420 exposures on 205 nights after cuts.','CARMENES':'Only J17364+683 prior discovery DR1 in Prong2A. 41 exposures on 40 nights.','Keck':'CLS gl687 Inst j and k and BJD<2454548.45 only, Prong F first epoch. 73 exposures on 63 nights.'},evidence={k:dict(file=f,sha=digest(f))for k,f in claims.items()},scripts={p:digest(p)for p in ['gd_score.py','gd_tess.py']},xg=digest('outerrv/integrity.json')))
def clip(d,k,lo):
    y=d[k];dev=abs(y-y.median());return d[dev<=max(lo,5*1.4826*dev.median())].copy()
def compress(d,plus=0):
    t=[]
    for (n,inst),v in d.groupby([np.floor(d['bjd']-2400000.+plus),'inst']):
        w=1/v.err.to_numpy()**2
        row=dict(inst=inst,bjd=np.average(v.bjd,weights=w),rv=np.average(v.rv,weights=w),err=w.sum()**-.5,n=len(v))
        for k in ['sval','berv','halpha','dlw','ccf_fwhm','ccf_bis','tlpeh2o']:
            row[k]=v[k].mean()if k in v else np.nan
        t.append(row)
    return pd.DataFrame(t).sort_values('bjd')
def extract():
    info=json.loads((OUT/'scope.json').read_text())
    if digest(__file__)!=info['code']or digest('outerrv/integrity.json')!=info['xg']:raise ValueError('scope')
    for item in info['evidence'].values():
        if digest(item['file'])!=item['sha']:raise ValueError('changed evidence')
    prior=Path(os.environ.get('HIST','previous'))
    a=Path('../rv_infrared/data/prong1_spirou_headers/Gl687_vfits_headers.csv')
    b=Path('../rv_neon/data/carmenes_rvs.parquet')
    c=prior/'data/rv/cls6.parquet'
    sp=pd.read_csv(a)
    assert len(sp)==432 and sp.uri.nunique()==432 and set(sp.drsobjn)=={'GL687'}
    sp=sp[sp.version=='0.7.295'].dropna(subset=['bjd','mkt_arv_ms']).copy()
    sp['rv']=sp.mkt_arv_ms+1000*sp.rv_drift_kms.fillna(0.)
    sp['err']=sp.mkt_aerv_ms.fillna(3.).clip(1.,25.)
    sp['inst']='SPIRou'
    ir=clip(compress(clip(sp,'rv',40.)),'rv',35.)
    assert (len(ir),ir.n.sum())==(205,420)
    ir['rv']-=ir.rv.median()
    ca=pq.read_table(b,filters=[('object','=','J17364+683')],columns=['object','bjd','a_rv','err_a_rv','halpha','dlw','ccf_fwhm','ccf_bis','berv']).to_pandas()
    assert len(ca)==41 and set(ca.object)=={'J17364+683'}
    ca=ca.rename(columns={'a_rv':'rv','err_a_rv':'err'}).dropna(subset=['bjd','rv','err'])
    ca['inst']='CARMENES';ca['err']=ca.err.clip(lower=.2)
    vis=compress(clip(ca,'rv',30.),.5)
    assert len(vis)==40 and abs(np.ptp(vis.bjd.to_numpy())-353.238915754)<1e-5
    k=pq.read_table(c,filters=[('CPS','=','gl687'),('Inst','in',['k','j']),('BJD','<',2454548.45)],columns=['CPS','Inst','BJD','RVel','e_RVel','SVal']).to_pandas()
    assert len(k)==73 and k.BJD.max()<2454548.45 and set(k.CPS)=={'gl687'} and set(k.Inst)=={'j','k'}
    d=k.rename(columns={'BJD':'bjd','RVel':'rv','e_RVel':'err','Inst':'inst','SVal':'sval'}).dropna(subset=['bjd','rv','err'])
    tmp=[]
    for group,g in d[d.err>0].groupby('inst'):
        m=g.err.median();g=g[g.err<=max(25.,5*m)]
        for _ in range(2):g=clip(g,'rv',5*max(3*m,10.))
        tmp.append(g)
    k=pd.concat(tmp);k['err']=k.err.clip(lower=.2);k['inst']='Keck_'+k.inst
    kep=compress(k)
    assert len(kep)==63 and abs(np.ptp(kep.bjd.to_numpy())-3944.087048)<1e-5
    data=pd.concat([kep,vis,ir]).sort_values('bjd')
    names=['Keck','CARMENES','SPIRou']
    summary={n:dict(night=int(len(x)),retained=int(x.n.sum()),span=float(np.ptp(x.bjd.to_numpy())))for n,x in zip(names,[kep,vis,ir])}
    record=OUT/'nightly.csv.gz'
    export=data.to_csv(index=False,float_format='%.14g')
    import gzip
    raw=gzip.compress(export.encode(),mtime=0)
    if record.exists():
        if gzip.decompress(record.read_bytes())!=export.encode():raise ValueError('changed nightly values')
    else:record.write_bytes(raw)
    m=OUT/'extract.json'
    rv=dict(scope=digest(OUT/'scope.json'),selected=summary,nightly=digest(record),headers=digest(a))
    if m.exists()and json.loads(m.read_bytes())!=rv:raise ValueError('extract mismatch')
    if not m.exists():receipt(m,rv)
    print('Spent only',summary,rv['nightly'])
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--scope']:earliest()
    elif sys.argv[1:]==['--extract']:extract()
    else:raise SystemExit('Use --scope once, then --extract against the earlier spent datasets.')
