"""Pre-test power and polarity checks on approved C5/C6 data only."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from recurrence_prior import EPIC,DEST,SPARSE,discovery,read,save,shape,CYCLES,inputs
from recurrence_score import OFFSET,WIDTH,P,DF,CORRECTIONS,MODELS,N,templates,bank,sample,evidence,eval_rows,describe,adjudicate,thresholds
from scipy.special import logsumexp
from precision_stress import fit


def controls():
    z=pd.read_csv(DEST.parent/'known.csv')
    rows=[]
    for name,q in z.groupby('name'):
        epi=int(q.epic.iloc[0])
        assert epi in {211331236,211579112,211916756}
        _,fc,ss,_=inputs(epi,5)
        for tag,data in [('FCOR',fc[0]),('FCOR_discovery',fc[0]),('SFF',ss[0])]:
            _,t,y,s=data[:4]
            if tag=='FCOR':
                good=data[-1]==0
                t=t[good];y=y[good]
            trials=[]
            for event in q.itertuples():
                u=fit(t,y,s,event.tc,event.d,1,1,3.6)
                if u:trials.append(u)
            a=pd.DataFrame(trials)
            if a.empty:
                rows.append(dict(epic=epi,name=name,source=tag,n=0))
                continue
            w=a.error**-2
            depth=np.sum(a.depth*w)/w.sum()
            rows.append(dict(epic=epi,name=name,source=tag,n=len(a),z=depth*np.sqrt(w.sum()),depth=depth,
                           n_positive=sum(a.z>0),strongest_rise=-a.z.min()))
    save('control_depths.csv',rows)


def calibrate(prof,models,rows):
    grid=eval_rows(prof,models,np.zeros(1));out={}
    for sg in CORRECTIONS:
        ref=rows[rows[:,0]==sg]
        v=grid[grid[:,0]==sg][0]
        r=dict(short=v[2],long=v[3],mixture=v[4],short_minus_long=v[5],exclusive=v[6])
        for key,j in [('mixture_rank',4),('short_rank',2),('long_rank',3)]:
            r[key]=(1+sum(ref[:,j]>=v[j]))/(1+len(ref))
        r['diagnostics']=describe(prof,models,sg)
        out['dip'if sg==1 else'rise']=r
    return out


def sign_test(x,y,sg):
    def flip(row):
        return dict(dip=row['rise'],rise=row['dip'])if sg<0 else row
    return thresholds(flip(x),flip(y))


def mock(shift,true,streams,models,idx,sg,scale):
    arr=read(true)
    e,p,d,h,r=arr[idx]
    t0=[e+j*p+shift for j in CYCLES[true]]
    for tag,(t,f,sig)in streams.items():
        y=f.copy()
        for tc in t0:y-=sg*r*scale*shape(t-tc,d,h)
        yield tag,bank((t,y),models,shift,.5*P)


def run():
    star,row,streams=discovery()
    controls()
    models=templates()
    midpoint=np.mean([np.median(t)for t in models['short'].times])
    align=2424.-midpoint
    phases=[];reference={}
    for key,(t,f,s)in streams.items():
        q=bank((t,f),models,align,.5*P)
        r=eval_rows(q,models,OFFSET)
        reference[key]=r
        for sg in (1.,-1.):
            x=r[r[:,0]==sg]
            phases.append(dict(source=key,sign=sg,n=len(x),sigma=q.s,
                               **{k:np.quantile(x[:,4],a)for k,a in [('median',.5),('q90',.9),('q99',.99),('q999',.999),('maximum',1.)]}))
    save('calibration.csv',phases)
    print('Reference phases',phases,flush=True)
    tests=[]
    rng=np.random.default_rng(123819)
    # These C6 transplants share noise and are neither independent trials nor
    # estimates of the recovery rate in a future, physically different campaign.
    for kind,n in [('short',36),('long',18)]:
        offsets=np.linspace(-6.25,6.25,n)
        orders=rng.choice(N,n,replace=False)
        for j,i in enumerate(orders):
            shift=align+offsets[j]
            for scale in ([1.,1.45]if kind=='short'and j<18 else [1.]):
                for sg in CORRECTIONS:
                    profiles=dict(mock(shift,kind,streams,models,i,sg,scale))
                    runs={k:calibrate(v,models,reference[k])for k,v in profiles.items()}
                    trial=sign_test(runs['FCOR'],runs['SFF'],sg)
                    z=runs['FCOR']['dip'if sg==1 else'rise']
                    aux=runs['SFF']['dip'if sg==1 else'rise']
                    rev=sign_test(runs['FCOR'],runs['SFF'],-sg)['outcome']
                    tests.append(dict(alias=kind,ordinal=j,draw=i,sign=sg,scale=scale,
                              anchor=shift,short=z['short'],long=z['long'],mixture=z['mixture'],
                              rank=z['mixture_rank'],exclusive=z['exclusive'],short_sff=aux['short'],
                              outcome=trial['outcome'],reverse=rev,**trial['gates']))
            if j%6==0:print(kind,j,'of',n,flush=True)
    save('injections.csv',tests)
    q=pd.DataFrame(tests)
    print(q.groupby(['alias','scale','sign','outcome']).size(),flush=True)
    print(q.groupby(['alias','scale','sign'])[list(trial['gates'])].sum(),flush=True)


if __name__=='__main__':run()
