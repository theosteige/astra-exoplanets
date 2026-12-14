"""LCO date and position allocation only. No image retrieval."""
import epic211_praesepe as p
from epic211_archive import GID,TOP,RAW,put,emit,sha,now
import numpy as np,pandas as pd
import sys,json,hashlib
from scipy.spatial import cKDTree
from pathlib import Path
D=p.D/'sinistro'
EXT=RAW/'sinistro'
HOLD={7930527,7930530,7930533,7930536,7930540}
SPLIT=D/'assignment.json'
def phys():
    assert p.verify()=='c8bf634ee931849190570cf42536ddc224cca4e99b35714d0f2cb0c03d5b2e31'
    a=json.loads((p.D/'coverage.json').read_bytes())
    assert sha(p.D/'LCO.json')==a['inputs']['LCO'] and sha(p.D/'windows.csv')==a['windows']
    m=pd.DataFrame(json.loads((p.D/'LCO.json').read_bytes())['records'])
    w=pd.read_csv(p.D/'windows.csv').query("archive=='LCO' and model=='candidate'").set_index('index')
    x=m.join(w[['bkjd','minutes','prob','broad','shape','nominal_loss_ppm']])
    assert len(x)==269 and len(w)==269 and set(x[x.prob>0].id)==HOLD and set(x[x.broad>0].id)==HOLD
    assert set(x[x.id.isin(HOLD)].INSTRUME)=={'fl12'}
    x['role']=np.select([x.id.isin(HOLD),x.INSTRUME=='fl12'],['closed','train'],default='other')
    assert x.role.value_counts().to_dict()=={'closed':5,'train':32,'other':232}
    return x.sort_values('id').reset_index(drop=True)
def xyz(a,d):
    a,d=map(np.radians,(a,d))
    return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def pool():
    src=RAW/'optical/field/GaiaSource_1021_001_001.parquet'
    assert sha(src)=='da2b52c582a135cce49cbc1347b25d10c70dd5ac9880a24d040388a44ad28cb5'
    use='source_id ra dec pmra pmdec phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak'.split()
    g=pd.read_parquet(src,columns=use)
    g=g[(g.ra-130.34391).abs().lt(.36)&(g.dec-18.9338).abs().lt(.36)].sort_values('source_id').reset_index(drop=True)
    g['a18']=g.ra+g.pmra.fillna(0)*.60/3.6e6/np.cos(np.radians(g.dec))
    g['d18']=g.dec+g.pmdec.fillna(0)*.60/3.6e6
    q=xyz(g.a18,g.d18)
    g['sep']=cKDTree(q).query(q,k=2)[0][:,1]*206264.806
    files=[TOP/'k2/design/sample.csv',*sorted((TOP/'k2/design').glob('*/sample.csv')),TOP/'k2/design/optics/analog.csv',TOP/'survey/hybrid/stars.csv.gz',TOP/'frontier/stars.csv.gz',TOP/'ffi2/roster.csv',TOP/'revisit/allocation.csv.gz',TOP/'far/far1/stars.csv']
    stamp={};guards=[]
    for f in files:
        if not f.is_file():raise FileNotFoundError(f)
        t=pd.read_csv(f,low_memory=False)
        a,d=('ra16','dec16')if 'ra16'in t else ('ra','dec')
        if a not in t or d not in t:
            assert 'epic'in t
            if 'Gaia'in t:t=g[g.source_id.isin(t.Gaia)]
            else:
                z=pd.read_csv(files[0],usecols=['epic','ra','dec'])
                assert set(t.epic).issubset(z.epic),(f,len(set(t.epic)-set(z.epic)))
                t=z[z.epic.isin(t.epic)]
            a,d='ra','dec'
        z=t.dropna(subset=[a,d])
        z=z[(z[a]-130.34391).abs().lt(.45)&(z[d]-18.9338).abs().lt(.45)]
        stamp[str(f.relative_to(TOP))]=dict(sha=sha(f),n=len(z))
        if len(z):guards.append(xyz(z[a],z[d]))
    g['guard']=cKDTree(np.vstack(guards)).query(q)[0]*206264.806
    target=g.source_id==int(GID)
    eligible=(g.guard>45.)&(g.sep>9)&g.phot_g_mean_mag.between(11.4,17.5)&g.bp_rp.between(.1,4.3)&g.ruwe.between(.70,1.4)&(g.ipd_frac_multi_peak<3)
    h=g[target|eligible].copy()
    h['role']=['science' if i==int(GID)else ('audit' if int(hashlib.sha256(f'burst-211-{i}'.encode()).hexdigest()[:8],16)%4==0 else 'fit')for i in h.source_id]
    assert target.sum()==1 and (h.role=='science').sum()==1
    return h,dict(guards=stamp,parent=json.loads(src.with_suffix('.json').read_bytes()))
def verify():
    a=json.loads(SPLIT.read_bytes())
    for f,h in a['inputs'].items():assert sha(TOP/f)==h,f
    x=pd.read_csv(D/'frames.csv',float_precision='round_trip')
    assert x[x.role=='closed'].id.tolist()==sorted(HOLD) and set(x[x.role=='train'].id)==set(a['training'])
    assert sha(SPLIT)==SPLIT.with_suffix('.sha256').read_text().split()[0]
    return x,pd.read_csv(D/'positions.csv',float_precision='round_trip')
def register():
    assert not SPLIT.exists()
    x=phys()
    h,meta=pool()
    for a,n in [(h,'positions'),(x,'frames')]:put(D/(n+'.csv'),a.to_csv(index=False).encode())
    meta['inputs']={str(f.relative_to(TOP)):sha(f)for f in [D/'positions.csv',D/'frames.csv',D/'DESIGN.md',p.D/'coverage.json',p.D/'LCO.json',p.D/'windows.csv',p.LOCK,Path(__file__).resolve(),TOP/'src/epic211_lco_offset.py']}
    put(SPLIT,emit(dict(utc=now(),training=x.query("role=='train'").id.tolist(),test=sorted(HOLD),**meta)))
    put(SPLIT.with_suffix('.sha256'),(sha(SPLIT)+'  assignment.json\n').encode())
    print(sha(SPLIT),verify()[1].role.value_counts())
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='register':register()
    elif sys.argv[1]=='verify':print(sha(SPLIT),len(verify()[0]))
    else:print(phys().role.value_counts(),pool()[0].role.value_counts())
