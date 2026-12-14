"""Discovery-only one- and two-event search on the signed singlefold roster."""
from pathlib import Path
from types import SimpleNamespace
import gzip
import json
import sys
import time
import numpy as np
import pandas as pd
from acquire import sha
from nearby_catalog import pin
from singlefold_data import authorize,roster,inputs,scale
from singlefold_kernel import CAD,shape,phase
from sparse_event_kernel import evaluate,isolated,pairs,duration_reference

DESIGN=Path('design/sparse_events')
OUT=Path('findings/sparse_events')
PARENT='6c6af145562b051d222380a2263905279aae1d8ad1d76eb4b7f65642ec3ed8c9'


def save(name,rows):
    frame=pd.DataFrame(rows)
    b=frame.to_csv(index=False,float_format='%.11g',lineterminator='\n').encode()
    if name in ('diagnostics','seeds','single','double'):
        pin(OUT/(name+'.csv.gz'),gzip.compress(b,mtime=0,compresslevel=6))
    else:pin(OUT/(name+'.csv'),b)


def load(digest):
    raw=(DESIGN/'lock.json').read_bytes()
    if sha(raw)!=digest:raise ValueError('Unexpected digest')
    spec=json.loads(raw);assert spec['parent']==PARENT
    for k,v in spec['files'].items():
        if sha(Path(k).read_bytes())!=v:raise ValueError(k+' changed')
    authorize(PARENT)
    return roster()


def analysis(r,train,fc,ss):
    grid,seeds,rows=evaluate(train,r,fc,ss)
    single=[z for a in rows if (z:=isolated(a,r,grid))is not None]
    double=list(pairs(rows,r,grid))
    return seeds,rows,single,double


def inject(train,fc,ss,p,e,d,depth):
    def fake(t,f):
        return f-depth*shape(phase(t,p,e),d)
    t,y=train
    a=[(c,t,fake(t,f),s,gaps,q)for c,t,f,s,gaps,q in fc]
    b=[(c,t,fake(t,f),s)for c,t,f,s in ss]
    return (t,fake(t,y)),a,b


def calibration(r,train,fc,ss):
    rng=np.random.default_rng(r.epic+124000000)
    t,y=train
    T=np.ptp(t);sigma=scale(t,y)
    for two in (False,True):
        lo=max(T*(.386 if two else .56),1.02*r.prv)
        hi=min(T*(.845 if two else 1.25),.97*r.pem)
        meta=dict(epic=r.epic,kind='double'if two else 'single')
        if hi<=lo:
            for sg in (1,-1):yield dict(**meta,sign=sg,feasible=False)
            continue
        p=np.exp(rng.uniform(np.log(lo),np.log(hi)))
        a=max(.80,T-(2 if two else 1)*p+.25)
        b=min(p-.25,T-(p if two else 0.)-.80)
        assert b>a
        e=t[0]+rng.uniform(a,b)
        d=duration_reference(p,r)*rng.uniform(.66,1.035)
        want=(5.0 if two else 7.)*(1.36 if r.epic%2==0 else 1.)
        h=shape(phase(t,p,e),d)
        amp=min(30000.,want*sigma*np.sqrt(1.+int(two))/max(.001,np.sqrt(h@h)))
        for sg in (1,-1):
            trial=inject(train,fc,ss,p,e,d,sg*amp)
            seeds,rows,single,double=analysis(r,*trial)
            anchors=[e,e+p]if two else [e]
            def all_found(x,sign):
                return all(any(abs(z['tc']-tc)<.53*d and z['sign']==sign for z in x)for tc in anchors)
            def matched(sign):
                if two:return any(z['sign']==sign and abs(z['a']-e)<.53*d and abs(z['b']-e-p)<.53*d and z['cycles']==1 for z in double)
                return all_found(single,sign)
            yield dict(**meta,sign=sg,feasible=True,p=p,e=e,d=d,depth=amp,desired_per_event=want,
                       radius=r.r*109.076*np.sqrt(amp*1.e-6),seed=all_found(seeds,sg),
                       diagnostic=all_found(rows,sg),matched=matched(sg),reverse=matched(-sg))


def controls(r,train,seeds,rows):
    known=pd.read_csv('findings/singlefold/controls.csv')
    t=train[0]
    for ref in known[known.epic==r.epic].itertuples():
        p=ref.period;e=ref.epoch;d=ref.duration
        for j in range(int(np.ceil((t[0]-e)/p)),1+int(np.floor((t[-1]-e)/p))):
            tc=e+j*p
            row=dict(epic=r.epic,name=ref.name,cycle=j,tc=tc,d=d,points=int((abs(t-tc)<.5*d).sum()))
            for polarity,sign in [('dip',1),('rise',-1)]:
                nearby=[v for v in seeds if v['sign']==sign and abs(v['tc']-tc)<.63*d]
                accepted=[v for v in rows if v['sign']==sign and abs(v['tc']-tc)<.63*d]
                row[polarity+'_seed']=bool(nearby)
                row[polarity+'_diagnostic']=bool(accepted)
                row[polarity+'_lone']=any(v['lone']for v in accepted)
                row[polarity+'_dual']=any(v['dual']for v in accepted)
            yield row


def mock():
    t=2306.+np.arange(3600)*CAD
    rng=np.random.default_rng(432000)
    r=SimpleNamespace(epic=1,train=(5,),prv=17.,pem=85.,prg=24.,r=.33,mass=.31,dur_h=2.77)
    y=rng.normal(0,385.,len(t));g=np.arange(t[0]+.3,t[-1],.27)
    fc=[(5,t,y,385.,g,np.zeros(len(t),int))]
    ss=[(5,t,y+rng.normal(0.,100.,len(t)),399.)]
    result=[]
    for kind,p,e,d in [('single',58.,2340.45,.147),('double',38.1,2322.72,.135)]:
        test=inject((t,y),fc,ss,p,e,d,1930.)
        for sg in (1,-1):
            x,a,b=test
            tr=(t,x[1]*sg)
            fc0=[(c,u,f*sg,s,reset,q)for c,u,f,s,reset,q in a]
            ss0=[(c,u,f*sg,s)for c,u,f,s in b]
            seeds,diag,single,double=analysis(r,tr,fc0,ss0)
            good=([z for z in single if abs(z['tc']-e)<.5*d]if kind=='single'else
                  [z for z in double if abs(z['a']-e)<.5*d and abs(z['p']-p)<.6*d])
            assert good,(kind,diag)
            assert all(v['sign']==sg for v in good)
            result.append(dict(kind=kind,sign=sg,rank=max(z['rank']for z in good)))
    assert all(np.isclose(a['rank'],b['rank'],atol=1.e-11)for a,b in zip(result[::2],result[1::2]))
    return result


def run(digest):
    stars=load(digest)
    OUT.mkdir(exist_ok=True,parents=True)
    begin=time.monotonic()
    whole=[];all_diag=[];one=[];two=[];known=[];tests=[];inventory=[]
    for i,(e,r)in enumerate(stars.items()):
        train,fc,ss,info=inputs(e,r.train[0])
        seeds,rows,singles,doubles=analysis(r,train,fc,ss)
        inventory.append(dict(epic=e,campaign=r.train[0],role=r.role,seeds=len(seeds),diagnostics=len(rows),
                              single=len(singles),double=len(doubles)))
        if r.role=='positive_control':
            known.extend(controls(r,train,seeds,rows))
            continue
        whole.extend(dict(epic=e,**v)for v in seeds)
        all_diag.extend(rows);one.extend(singles);two.extend(doubles)
        if e%13==0:tests.extend(calibration(r,train,fc,ss))
        for kind,items in [('single',singles),('double',doubles)]:
            for v in items:
                if v['sign']==1 and v['rank']>=5.0:
                    print(kind,e,round(v['rank'],3),round(v['radius'],3),
                          round(v.get('tc',v.get('p')),5),flush=True)
        if (i+1)%50==0:print('Processed',i+1,'of',len(stars),'after',round(time.monotonic()-begin,1),flush=True)
    assert len(inventory)==643 and len(tests)==244
    for name,rows in [('seeds',whole),('diagnostics',all_diag),('single',one),('double',two),
                      ('known',known),('injections',tests),('counts',inventory)]:save(name,rows)
    print('Events',len(whole),len(all_diag),'single',len(one),'pairs',len(two),flush=True)


if __name__=='__main__':
    if sys.argv[1]=='--mock':print(mock())
    else:run(sys.argv[1])
