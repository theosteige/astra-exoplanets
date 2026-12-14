"""Preserve original null scores, adding the single signed morphology veto."""
import sys
import numpy as np
import pandas as pd
from fill_flare import alternative,refine
from fill_return_second import STAGE,LOG
from fill_return_score import project,profile,inject,GRID,DEPTH,CAD,DSTEP,clock
from fill_return_data import control,authorize,CTRL,roster,emit,read
from fill_return_controls import LEDGER,PIX,TOL


def tails(a,fc):
    z=np.zeros(len(GRID))
    if fc is None:return np.full(len(z),np.nan),[]
    z[~fc.ok]=np.nan;z[fc.ok]=fc.z[fc.ok]
    tab=[]
    for j,v in enumerate((3,4,5,6)):
        ok=fc.ok&((fc.centers==v)if v<6 else (fc.centers>=6))
        for sg in (1,-1):
            x=sg*z[ok]
            r=dict(epic=a.epic,sign=sg,centers=v,valid=len(x),mass=np.sum(clock()[ok]),
                  highest=x.max()if len(x)else np.nan)
            for th in (3,4,5,6,7,8,10,12):r['ge'+str(th)]=np.sum(x>=th)
            tab.append(r)
    return z,tab


def rates(rows):
    q=pd.DataFrame(rows)
    a=q[(q.kind==0)&q.status.eq('ok')]
    r=a.groupby('epic').agg(maximum=('metric','max'),observer=('accepted_shape','max'),n=('metric','size')).reset_index()
    assert set(r.n)=={2}
    original=np.array([x for x in r.maximum.values])
    rec=[]
    for (e,k),g in q.groupby(['epic','kind'],sort=False):
        ref=r[r.epic!=e]
        for h in g.to_dict('records'):
            alt=g.loc[g.sign.eq(-h['sign']),'accepted_shape'].iloc[0]
            p=(1.+(ref.maximum.values>=h['metric']).sum())/(1.+len(ref))
            hit=bool(h['accepted_shape']and not alt and p<=.02 and len(ref)>=75)
            h['challenge_p']=p
            h['admitted']=hit
            h['recovered']=bool(hit and h['kind']==h['sign']and abs(h['epoch']-h['epoch_inj'])<=TOL)
            rec.append(h)
    return pd.DataFrame(rec),r


def record(dest,analogs,fields,rows):
    z=np.vstack(analogs)
    f=pd.DataFrame(dict(epoch_bkjd=GRID,valid=np.isfinite(z).sum(axis=0),positive=(z>=4.5).sum(axis=0),
        negative=(z<=-4.5).sum(axis=0),median=np.nanmedian(z,axis=0)))
    emit(dest/'cadence.csv.gz',f)
    emit(dest/'signed_tails.csv.gz',pd.DataFrame(fields))
    q,u=rates(rows)
    emit(dest/'raw_challenge.csv.gz',q)
    emit(dest/'paired.csv',u)
    print('Comparisons',len(u),'peak',u.maximum.max(),'above local gates',u.observer.sum(),flush=True)
    for sg in (1,-1):
        a=q[(q.kind==sg)&(q.sign==sg)]
        print('Injected sign',sg,'local',a.accepted_shape.sum(),'recovered',a.recovered.sum(),'of',len(a),flush=True)
    return q,u


def known():
    a=control(CTRL)
    s=read(PIX/'controls.csv')
    f=read(LEDGER/'known_events.csv')
    tests=[]
    for r in s.itertuples():
        for v in f[f.name==r.source].itertuples():
            for sg in (1,-1):
                h=alternative(a,v.center,sg,r.duration)
                tests.append(dict(source=r.source,center=v.center,fc_z=v.fc_z,sign=sg,**(h or {})))
    q=pd.DataFrame(tests)
    emit(LOG/'known_shapes.csv',q)
    print(q.assign(preferred=q.delta>=np.log(3.)).groupby(['source','sign']).preferred.sum(),flush=True)


def run():
    s=read(LEDGER/'all_scores.csv.gz')
    stars=roster()
    assert set(s.epic)==set(stars)
    rows=[];analogs=[];fields=[]
    for e,g in s.groupby('epic',sort=False):
        a=control(e)
        fc=profile(a,'fc',GRID)
        z,v=tails(a,fc)
        analogs.append(z);fields.extend(v)
        for r in g.to_dict('records'):
            b=inject(a,r['epoch_inj'],r['kind']*DEPTH)if r['kind']else a
            rows.append(dict(**r,**refine(b,r)))
    record(LOG,analogs,fields,rows)


if __name__=='__main__':
    authorize(sys.argv[1])
    known()
    run()
