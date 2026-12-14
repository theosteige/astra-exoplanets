"""Audit the closed late-sector experiment, with no changes to eligibility.
From the campaign workspace or habitable-zone, use --cached for the 220
local calibrated files and full cadence diagnostics. No network requests.
"""
import hashlib, json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parents[1]
DIR=ROOT/'frontier'/'validation'
P=DIR/'result'
LOCK='595952e17d2776169c806143df9e43560b7434d9713351bef0f4c64b363e7fd0'
def H(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(f):return json.loads((DIR/f).read_bytes())
def key(j):return int(j['source_id']),int(j['tic']),int(j['sector'])
def audit():
    assert H(DIR/'lock.json')==LOCK and __debug__
    wh=read('lock.json');tr=read('transport.json')
    assert tr['binding']==LOCK and H(ROOT/'src/frontier_staged.py')==tr['adapter']
    for f,sig in wh['dependencies'].items():assert H(ROOT/f)==sig,f
    sources=read('early.json');req=read('access.json');test=read('result/test.json')
    early={(int(r['source_id']),s)for r in sources for s in r['good']}
    rec=read('result/receipts.json');jobs={key(r):r for r in req}
    assert len(jobs)==len(rec)==len(set(key(v['job'])for v in rec))==220
    assert len({k[0] for k in jobs})==60
    assert not early.intersection({(a,c)for a,b,c in jobs})
    assert len(early) and max(s for a,s in early)<=55
    assert min(c for a,b,c in jobs)==56 and max(c for a,b,c in jobs)==110
    for v in rec:
        assert jobs[key(v['job'])]==v['job'] and v['lock']==LOCK
        assert wh['utc']<tr['utc']<v['started']<=v['retrieved']<=v['complete']
        assert v['samples']>=v['quality0']>80
        assert all(len(x)==64 for x in v['physical'].values())
        if '--cached'in sys.argv:
            j=v['job']
            f=Path('remaining_ffi')/'heldout'/str(j['tic'])/str(j['sector'])
            assert H(f.with_suffix('.npz'))==v['npz']
            assert json.loads(f.with_suffix('.json').read_bytes())==v
    tab=pd.read_csv(DIR/'forecast.csv.gz').set_index('index_')
    assert tab.index.is_unique and len(tab)==len(test)==len({a['index_']for a in test})==232
    events=[];scores=[]
    for a in test:
        i=a['index_'];r=tab.loc[i]
        assert not a['missing'] and r.tic==a['tic']and a['sign']==r.sign and int(a['source_id'])==r.source_id
        assert np.isclose(a['period'],r.p_p) and np.isclose(a['depth_ppm'],r.sign*r.p_dep)
        s=a['scores'];v=s['prf'];amp=v['amplitude']
        checks=[v['events']>=2,v['positive']>=2,v['frac']<=.8,v['z_cal']>=5,
            (v['drop'] or 0)>=2,v['shifts']>=65536 and 232*v['p']<.05,
            min(s['small']['z_cal']-2.5,s['static']['z_cal']-3,s['quadratic']['z_cal']-2.5)>=0.,
            v['log_pred']>=5 and v['log_inverse']<0,(v['consistency'] or 0)>.001,
            amp!=None and .35<=amp<=1.8 and abs(amp-1)<=3.5*v['amplitude_err']]
        names='coverage positive information strength deletion phase alternate predictive consistency depth'.split()
        assert all(checks)==a['pass_test']and [k for k,q in zip(names,checks)if not q]==a['reasons']
        assert len(set(b['cycle']for b in a['events']))==v['events']
        ids={k:a[k]for k in ['index_','tic','sign','period','depth_ppm','radius']}
        scores.append(dict(**ids,**v,**{k:s[k]['z_cal']for k in ['static','quadratic','small']},fail=','.join(a['reasons'])))
        for b in a['events']:
            assert (int(a['source_id']),a['tic'],b['sector']) in jobs
            events.append(dict(**ids,**b))
    z=pd.DataFrame(scores)
    print('Split',len(wh['dependencies']),len(early),len(rec),len(test),'trials.')
    print('Earliest start',min(v['started']for v in rec),'last completion',max(v['complete']for v in rec))
    print('Samples',sum(v['samples']for v in rec),'quality zero',sum(v['quality0']for v in rec))
    for sign,v in z.groupby('sign'):
        x=v[v.events>=2]
        print(sign,len(v),v.tic.nunique(),len(x),x.tic.nunique(),int((x.expected>=5).sum()),'z≥3,5',int((x.z_cal>=3).sum()),int((x.z_cal>=5).sum()),'min p',x.p.min(),'max drop',x['drop'].max())
    assert not(z.fail=='').any()
    tables={'scores':z,'events':pd.DataFrame(events)}
    if '--cached'in sys.argv:
        rows=[]
        for sign,q in z.groupby('sign'):
            i=q.loc[q.z_cal.idxmax(),'index_']
            for item in (x for x in events if x['index_']==i):
                fn=Path('remaining_ffi')/'heldout'/str(item['tic'])/(str(item['sector'])+'.npz')
                with np.load(fn)as data:
                    hrs=(data['t']-item['epoch'])*24.
                    ok=(np.abs(hrs)<16.)
                    f=pd.DataFrame({k:data[k][ok]for k in ('prf','small','static','sky','motion_x','motion_y','raw_ap','slope_x','slope_y')})
                    vals=f-f.median()
                    h=np.floor(hrs[ok]).astype(int)
                    m=vals.groupby(h).median()
                    for low,b in m.iterrows():
                        rows.append(dict(tic=item['tic'],sector=item['sector'],cycle=item['cycle'],sign=sign,
                            epoch=item['epoch'],hour_start=low,n=int((h==low).sum()),**b))
        tables['extreme_windows']=pd.DataFrame(rows)
    for name,q in tables.items():
        f=P/(name+'.csv')
        if '--save'in sys.argv:q.to_csv(f,index=False)
        else:
            reference=pd.read_csv(f,keep_default_na=True)
            pd.testing.assert_frame_equal(q.replace('',np.nan),reference,atol=2.e-11,rtol=1.e-10,check_dtype=False)
if __name__=='__main__':audit()
