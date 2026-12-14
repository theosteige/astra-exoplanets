"""Comparison-only campaign. Report every signed recovery, gap and null."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import beta
from fill_track_data import (authorize,source,PLAN,OUT,REG,PERMIT,read,emit,save,sample_records,POS,sha)
from fill_track_score import (GRID,DSTEP,CAD,nearest,accepted,layout,judge,measure,inject,compare)

TOL=.041


def calibration():
    rows=[]
    known=read(PLAN/'known.csv')
    for e in POS:
        a=source(e)
        for r in known[known.epic==e].itertuples():
            L=layout(a,r.pl_trandur/24.)
            f=measure(a,L)if L is not None else None
            t0=r.pl_tranmid-2454833.;p=r.pl_orbper
            pred=t0+p*np.arange(1,601)
            pred=pred[(pred>=GRID[0])&(pred<=GRID[-1])]
            for t in pred:
                j=int(np.argmin(abs(GRID-t)))
                q=dict(epic=e,planet=r.pl_name,t0=t0,period=p,duration=r.pl_trandur,expected=t,trial=GRID[j],usable=False)
                if L is not None:
                    match=np.flatnonzero(L.ix==j)
                    if match.size:
                        i=int(match[0])
                        q.update(usable=True,z=f.z[i],amplitude=f.d[i],sap=f.s['sap'].z[i],sf=f.s['sf'].z[i],pdc=f.s['pdc'].z[i])
                rows.append(q)
    d=pd.DataFrame(rows)
    if 'z'not in d:d['z']=np.nan
    emit(OUT/'known_events.csv',d)
    out=[]
    for name,f in d.groupby('planet'):
        z=f.z.dropna().values;n=len(z)
        out.append(dict(epic=f.epic.iloc[0],planet=name,predicted=len(f),usable=n,
               clipped=np.clip(z,-6.,6.).sum()/np.sqrt(max(1,n)),
               z_pos=np.sum(z>=2.),z_neg=np.sum(z<=-2.),
               top=z.max()if n else np.nan,opposite=-z.min()if n else np.nan))
    k=pd.DataFrame(out);emit(OUT/'known.csv',k)
    print(k.round(2).to_string(index=False),flush=True)
    return d


def stats(records):
    frame=pd.DataFrame(records)
    null=frame[(frame.input==0)&frame.qualified]
    r=null.groupby('epic').agg(count=('sign','size'),maximum=('stat','max'),candidate=('local','max')).reset_index()
    assert (r['count']==2).all()
    emit(OUT/'null_pairs.csv',r)
    final=[]
    for (e,idx,src),g in frame.groupby(['epic','number','input'],sort=False):
        ref=r.loc[r.epic!=e,'maximum'].to_numpy()
        plus,=g[g.sign==1].to_dict('records')
        minus,=g[g.sign==-1].to_dict('records')
        for row,anti in [(plus,minus),(minus,plus)]:
            h=compare(row,anti,ref)
            correct=bool(src==row['sign'] and h['pass_all']and abs(row['actual']-row['epoch'])<=TOL)
            final.append(dict(**row,**h,recovered=correct))
    f=pd.DataFrame(final)
    emit(OUT/'ledger.csv.gz',f)
    return f,r


def summary(f):
    rows=[]
    for sg in (1,-1):
        a=f[(f.input==sg)&(f.sign==sg)].copy()
        assert len(a)==231 and a.epic.nunique()==77
        for lab,mask in [('all',a.mag.notna()),('bright',a.mag<14.0),('similar',a.mag.between(14.,15.25,inclusive='left')),
             ('faint',a.mag>=15.25),('one',a.number==0),('two',a.number==1),('three',a.number==2)]:
            b=a[mask]
            selected=b.covered&b.qualified
            for kind,x in [('attempts',b),('covered',b[selected])]:
                n=len(x);k=int(x.recovered.sum())
                nstar=x.epic.nunique()
                yes=x[x.recovered].epic.nunique()
                u,v=interval95(yes,nstar)
                rows.append(dict(sign=sg,bin=lab,population=kind,attempted=len(b),used=n,
                        measured=int(b.qualified.sum()),covered=int(selected.sum()),local=int(x.local.sum()),passed=int(x.pass_all.sum()),
                        recovered=k,rate=k/n if n else np.nan,stars=nstar,distinct=yes,at_least_one=yes/nstar if nstar else np.nan,
                        star_lower=u,star_upper=v))
    q=pd.DataFrame(rows)
    emit(OUT/'efficiency.csv',q)
    print(q[q.bin=='all'].round(3).to_string(index=False),flush=True)
    return q


def interval95(k,n):
    if not n:return np.nan,np.nan
    return (0. if not k else beta.ppf(.025,k,n-k+1),1. if k==n else beta.ppf(.975,k+1,n-k))


def ground():
    cases=read(PLAN/'injections.csv')
    rows=[];controls=[];tails=[]
    for i,(e,g)in enumerate(cases.groupby('epic',sort=False)):
        assert len(g)==3 and e not in POS
        a=source(e)
        L=layout(a)
        sched=[(-1,0.,0,0)]+[(v.number,v.t0,v.index,sg)for v in g.itertuples()for sg in (1,-1)]
        for index,tc,j,sg in sched:
            b=inject(a,tc,sg)if sg else a
            u,m=judge(b,L)
            act=L is not None and j in L.ix
            if not sg:
                w=np.full(len(GRID),np.nan)
                if L is not None:w[L.ix]=m.z
                controls.append(w)
            for sign,(h,z)in u.items():
                rec=dict(epic=e,mag=sample_records()[e].mag,channel=a.channel,n_total=len(a.t),
                    n_boresight=int(accepted(a).sum()),number=index,input=sg,epoch=tc,covered=act,**h)
                if act:
                    loc=int(np.flatnonzero(L.ix==j)[0])
                    rec['at_trial']=m.z[loc]
                if not sg and z is not None:
                    tails.append(dict(epic=e,sign=sign,n=len(z.score),maximum=z.score.max(),
                          **{'ge'+str(n):int((z.score>=n).sum())for n in (3,4,5,6,7,8,10,12)}))
                rows.append(rec)
        if i%10==0 or i==76:print('Calibration directions',i+1,flush=True)
    z=np.vstack(controls)
    v=pd.DataFrame(dict(t=GRID,valid=np.isfinite(z).sum(axis=0),pos4=(z>=4.).sum(axis=0),neg4=(z<=-4.).sum(axis=0),
                      median=np.nanmedian(z,axis=0)))
    emit(OUT/'simultaneous.csv.gz',v)
    emit(OUT/'tails.csv',pd.DataFrame(tails))
    return stats(rows)


def gate(known,log,ref,effect):
    z=known.z.dropna().values
    combined=float(np.clip(z,-6.,6.).sum()/np.sqrt(max(1,len(z))))
    detected=known.loc[known.z>=2.,'epic'].nunique()
    conditions=dict(comparison_count=bool(len(ref)>=51),
         low_local_false_count=bool(ref.candidate.sum()<=.05*len(ref)),
         calendar_sensitivity=bool(len(z)>=4 and combined>=5. and np.sum(z>=2.)>np.sum(z<=-2.)),
         both_systems=bool(detected==2))
    for sg in (1,-1):
        x,=effect[(effect.sign==sg)&effect.bin.eq('all')&effect.population.eq('attempts')].itertuples()
        conditions['coverage_'+str(sg)]=bool(x.covered>=25)
        conditions['efficacy_'+str(sg)]=bool(x.recovered>=6 and x.distinct>=4)
    q=dict(registration=sha(REG.read_bytes()),scored_stars=len(ref),null_candidates=int(ref.candidate.sum()),
          known_clipped=combined,known_valid=len(z),known_positive=int(np.sum(z>=2.)),known_inverted=int(np.sum(z<=-2.)),
          passed=all(conditions.values()),conditions=conditions)
    save(OUT/'quality.json',q)
    print(q,flush=True)


def run(digest):
    authorize(digest)
    known=calibration()
    f,r=ground()
    effect=summary(f)
    gate(known,f,r,effect)


if __name__=='__main__':run(sys.argv[1])
