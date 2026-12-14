"""Record an immutable failed prerequisite and diagnose its two counters. No additional scores."""
import sys
sys.path.insert(0,'design/interlock/imports')
import io,json,gzip,itertools
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from repeat079_calibrate import F,R,sha,hashes,catalog,checkrow,offline,serial,emit,pin,capacity,metadata
from repeat079_model import series,VETO
STAMP='472ba47333782bc0d8fe95a800d76148ba33cef40b79aff05d93ab886e4a7cb8'
REMOTE='4f0da0e5d21a43c7d7e6343d30a795eee7e8f73d'
U=F/'diagnostics'
def preflight():
    cap=hashes(STAMP)
    auth=json.loads((F/'authorization.json').read_bytes())
    assert auth['registered']==STAMP and auth['remote']==REMOTE and auth['utc']>auth['when']>cap['utc']
    assert sha((F/'decision.json').read_bytes())=='0b53a5c6530e1eece3f8c9b07327f607c4ffbd80569b2d4dc15bbe4c4ba6cd5d'
    assert sha((F/'failures.json').read_bytes())=='ca9b6423f994794a28a4e2a59f3aa6916f6a29f4a0607ee4d90bc592236b96c2'
    decision=json.loads((F/'decision.json').read_bytes())
    assert not decision['passed']and not decision['target_release'] and decision['checks']=={'complete':False}
    bad=json.loads((F/'failures.json').read_bytes())
    assert {b['epic']for b in bad}=={211900989,211410375}
    for e,v in catalog().items():
        q=json.loads(gzip.decompress((F/'runs'/f'{e}.json.gz').read_bytes()))
        assert q['registration']==STAMP and q['epic']==e and q['role']==v.role and auth['utc']<=q['start']<=q['end']
        if q['ok']:assert len(q['tests'])==(2 if e==212154564 else 4 if e==212072539 else 14)
        else:assert q in bad and q['detail']=='Fewer than 350 paired cadences'
    return bad
def count(e):
    # Diagnostic access is restricted to the two already-failed comparisons.
    assert e in [211900989,211410375]
    row=catalog()[e]
    ft,sff,mast=checkrow(e,18,row.role)
    def values(p,expected,k):
        data=p.read_bytes();assert sha(data)==expected
        with np.load(io.BytesIO(data),allow_pickle=False)as z:return [np.asarray(z[n],float)for n in k]
    t,f,q=values(ft,row.FCOR_packed,['t','f','q'])
    tm,qm=values(mast,row.SAP_packed,['TIME','SAP_QUALITY'])
    raw=gzip.decompress(sff.read_bytes());assert sha(raw)==row.SFF
    ts,_=series(raw)
    all_sff=np.fromstring(raw.split(b'\n',1)[1].replace(b'\n',b' ').strip().rstrip(b','),sep=',',dtype=float).reshape(-1,2)
    def near(u):
        j=np.clip(np.searchsorted(u,t),1,len(u)-1)
        j-=abs(u[j-1]-t)<abs(u[j]-t)
        return j,abs(u[j]-t)<.00025
    finite=np.isfinite(tm)
    k,m=near(tm[finite]);q0=qm[finite].astype(int)[k]
    _,n=near(ts)
    q=q.astype(int)
    paired=m&n
    yes=((q|q0)&VETO)==0
    cuts=dict(paired=paired,mission_clear=(q0&VETO)==0,fc_clear=(q&VETO)==0,fc_finite=np.isfinite(f),fc_positive=f>0)
    live=paired&yes&np.isfinite(f)&(f>0)
    d=dict(epic=e,role=row.role,mag=row.mag,channel=row.channel,fc_total=len(t),mission_total=len(tm),
        sff_all=len(all_sff),sff_ok=len(ts),sff_nonpositive=int(sum(all_sff[:,1]<=0)),mission_paired=m.sum(),sff_paired=n.sum(),
        joint=paired.sum(),after_mission=(paired&cuts['mission_clear']).sum(),after_combined=(paired&yes).sum(),
        after_finite=(paired&yes&cuts['fc_finite']).sum(),final=live.sum(),n_nonpositive=(f<=0).sum())
    assert live.sum()<350
    for key,cut in cuts.items():
        d[key+'_rejected']=(~cut).sum()
        d[key+'_unique']=(~cut&np.logical_and.reduce([w for k,w in cuts.items()if k!=key])).sum()
    bits=[]
    for typ,z in [('mission',q0),('FCOR',q)]:
        for b in range(31):
            number=1<<b
            if ((z&number)>0).any():bits.append(dict(epic=e,stream=typ,bit=number,masked=bool(number&VETO),
                    present=((z&number)>0).sum(),paired_with_bit=(paired&((z&number)>0)).sum()))
    return d,bits
def report():
    sys.addaudithook(offline);capacity()
    bad=preflight()
    read=lambda name:pd.read_csv(F/(name+'.csv.gz'))
    a=read('injections');null=read('nulls');known=read('known');s=read('inventory')
    assert (len(a),len(null),len(known),len(s))==(396,66,6,35)
    assert a.groupby(['epic','kind','rep']).sign.sum().eq(0).all()
    status=[];bits=[]
    for b in bad:
        x,y=count(b['epic']);status.append(x);bits.extend(y)
    emit(U/'lost.csv',pd.DataFrame(status));emit(U/'flags.csv',pd.DataFrame(bits))
    # Descriptive accounting only. The formal gate failed completeness before
    # any other criterion was evaluated. No alternate verdict is constructed.
    rows=[]
    for group in ('both','strict','same_role'):
        for controls in ('all','matched','outside'):
            q=a if group=='both' else a[a.role==group]
            if controls!='all':q=q[q.matched.eq(controls=='matched')]
            b=[r for r in catalog().values()if r.role!='known'and (group=='both'or group==r.role)and(controls=='all'or (controls=='matched')==r.matched)]
            for k in ['core','attenuated','impulse']:
                for sg in [1,-1]:
                    z=q[q.kind.eq(k)&q.sign.eq(sg)]
                    rows.append(dict(group=group,sample=controls,kind=k,sign=sg,assigned_stars=len(b),observed_stars=z.epic.nunique(),
                         assigned=2*len(b),observed=len(z),trigger=int(z.qualify.sum()),recovered=int(z.success.sum()),
                         sources=int(z.groupby('epic').success.max().sum()),coverage=int(z.p_coverage.ge(.45).sum())))
    emit(U/'descriptive.csv',pd.DataFrame(rows))
    print(pd.DataFrame(status).iloc[:,:16].to_string(index=False))
    print(pd.DataFrame(bits).query('masked==True').sort_values('present').tail(6).to_string(index=False))
    keys=known[known.sign==1]
    print('Positive',keys.success.sum(),'inverse',known[known.sign==-1].success.sum(),'nulls',null.qualify.sum(),
          'coverage matched',null[null.matched&null.sign.eq(1)].p_coverage.ge(.45).sum())
    print(pd.DataFrame(rows).query('sample=="matched" and kind=="core"').to_string(index=False))
if __name__=='__main__':report()
