"""Score only the unopened second comparison sample under its own release."""
from pathlib import Path
import sys,datetime,re,json,io,gzip
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from functools import lru_cache
from scipy.stats import beta
from fill_return_second import STAGE,LOG,RESERVE,SCOPE,CONTROL_HASH
from fill_return_catalog import PLAN,OUT,DATA,C18,EP,A,D,read,emit,save,sample,sha,offline,PDC_LOCK,LOCK
from fill_return_data import checked,align,roster
from fill_return_controls import LEDGER,PIX,TOL
from fill_return_challenge import tails,record
from fill_flare import refine
from fill_return_score import both,inject,GRID,DEPTH,SEED,DSTEP,clock,BANDS
from relay_power import interval

SECOND_SHA='cf6ca26c8dace67851b8d3bfd5dd3fd850c7feafd9235efad9b8433ded6874d7'
REG=STAGE/'registration.json'
SEAL=STAGE/'seal.json'
AUTH=RESERVE/'authorized.json'
ACTIVE=None


@lru_cache()
def controls():
    p=STAGE/'independent.csv'
    assert sha(p.read_bytes())==SECOND_SHA
    q=read(p)
    assert len(q)==100 and q.epic.is_unique and (q.role=='independent_comparison').all()
    assert (q.pair_prior>315.).all()and (q.separation>12000.).all()and(q.channel!=53).all()
    assert set(q['sub']).issubset({'everest_light','everest2'})
    assert not set(q.epic).intersection(set(roster())|{str(EP),'211331236'})
    assert all(sample()[int(e)].train==(5,18)and 18 not in sample()[int(e)].test for e in q.epic)
    return {r.epic:r for r in q.itertuples()}


def plan():
    stars=controls()
    rng=np.random.default_rng(SEED+1234)
    (lo,hi),=interval(18)
    q=np.flatnonzero((GRID>lo)&(GRID<hi))
    h=clock()[q]
    trial=rng.choice(q,p=h/h.sum(),size=len(stars))
    x=pd.DataFrame(dict(epic=list(stars),index_trial=trial,t0=GRID[trial]+rng.uniform(-.5*DSTEP,.5*DSTEP,len(trial)),amp=DEPTH))
    emit(STAGE/'trial.csv',x)


def validate(digest):
    if not __debug__:raise RuntimeError('Integrity checks require standard Python')
    assert sha(REG.read_bytes())==digest==json.loads(SEAL.read_bytes())['registration_sha256']
    u=json.loads(REG.read_bytes())
    assert u['scope']==SCOPE and u['campaign']==18 and u['n']==100
    assert set(u['epics'])==set(controls())
    assert list(read(STAGE/'trial.csv').epic)==list(controls())
    for p,h in u['inputs'].items():
        if sha(Path(p).read_bytes())!=h:raise RuntimeError('Changed dependency '+p)
    print('Verified independent comparison registration',digest,len(u['inputs']),flush=True)


def authorize(digest):
    global ACTIVE
    validate(digest)
    u=json.loads(AUTH.read_bytes())
    assert u['registration']==digest and u['clearance']=='comparisons'and u['scope']==SCOPE
    assert re.fullmatch('[0-9a-f]{40}',u['private_remote'])
    t=[datetime.datetime.fromisoformat(u[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc','opened_utc')]
    assert t[0]<=t[1]<=t[2]<=datetime.datetime.now(datetime.timezone.utc)
    sys.addaudithook(offline)
    ACTIVE=digest


def load(epic):
    assert ACTIVE and epic in controls()and epic!=str(EP)
    r=controls()[epic]
    p=A/'pdc'/f'{epic}_c18.npz'
    m=json.loads(p.with_suffix('.json').read_bytes())
    assert m['channel']==r.channel and m['sha256']==r.pdc and m['lock']==PDC_LOCK and m['npz']==r.p_npz
    y=checked(p,r.p_npz)
    p=A/r.sub/f'{epic}_18.npz'
    h=json.loads(p.with_suffix('.json').read_bytes())
    assert h['sha256']==r.ev and h['npz']==r.e_npz and h['url']==r.e_url
    v=checked(p,r.e_npz)
    p=A/'train'/f'{epic}_c18.txt.gz'
    s=json.loads(p.with_suffix('.json').read_bytes())
    assert s['mode']=='train'and s['sha256']==r.sff and s['lock']==LOCK
    assert all(str(f['epic'])==epic and f['camp']==18 for f in (s,h,m))
    b=gzip.decompress(p.read_bytes());assert sha(b)==r.sff
    return align(y,v,b,epic,18,r.channel)


def rescale(a,fc):
    if fc is None:return a,1.
    factor=np.clip(335.901/fc.sigma,.075,3.0)
    val={**vars(a)}
    for key in (*BANDS,'sap'):
        f=val[key]
        base=np.nanmedian(f[a.keep])
        val[key]=base+(f-base)*factor
    return NS(**val),factor


def interval95(k,n):
    return ((0. if not k else beta.ppf(.025,k,n-k+1)),(1. if k==n else beta.ppf(.975,k+1,n-k)))


def rates(dirn,q):
    first=dirn==LOG
    cat='pilot'if first else 'independent' if dirn.name=='unscaled'else 'matched_noise'
    rows=[]
    for sg in (1,-1):
        a=q[(q.kind==sg)&(q.sign==sg)]
        for label,sel in [('all',a.epic.notna()),('noise_250_450',a.fc_sigma.between(250.,450.)),
                        ('bright',a.mag.lt(14.5)),('medium',a.mag.between(14.5,15.75,inclusive='left')),
                        ('faint',a.mag.between(15.75,16.25,inclusive='left')),('very_faint',a.mag.ge(16.25))]:
            g=a.loc[sel];n=len(g)
            valid=g.status.eq('ok')
            covered=g.at_truth&valid
            hit=g.recovered
            for k,f in [('all',g.epic.notna()),('valid',valid),('at_truth',covered)]:
                m=f.sum();success=(hit&f).sum()
                lo,hi=interval95(success,m)if m else(np.nan,np.nan)
                rows.append(dict(sample=cat,sign=sg,bin=label,condition=k,n=n,used=m,excluded=n-m,
                              hit=success,rate=success/m if m else np.nan,lower=lo,upper=hi))
    return rows


def efficacy(unscaled,matched):
    pilot=read(LOG/'raw_challenge.csv.gz')
    known=read(LEDGER/'known.csv')
    shapes=read(LOG/'known_shapes.csv')
    conditions={}
    for name in ['K2-117 b','K2-117 c']:
        g=known[(known.name==name)&known.method.isin(['fc','sf','raw'])]
        conditions[name+' known-clock']=bool(len(g)==3 and(g.z_clipped>5.).all()and(g.n_pos>g.n_neg).all())
        s=shapes[shapes.source==name]
        conditions[name+' contrast']=bool(((s.sign==1)&(s.delta>=np.log(3.))).sum()>=1 and
            ((s.sign==-1)&(s.delta>=np.log(3.))).sum()==0)
    results=[]
    for key,q,dirn in [('pilot',pilot,LOG),('independent',unscaled,RESERVE/'unscaled'),('scaled',matched,RESERVE/'matched')]:
        results.extend(rates(dirn,q))
        r=read(dirn/'paired.csv')
        conditions[key+' measurable']=bool(len(r)>=75)
        conditions[key+' low local pass count']=bool(r.observer.sum()<=.05*len(r))
        for sg in (1,-1):
            a=q[(q.kind==sg)&(q.sign==sg)]
            assert len(a)==100
            if key=='pilot':
                g=a[a.fc_sigma.between(250.,450.)]
                conditions[key+' target-noise '+str(sg)]=bool(len(g)>=20 and g.recovered.sum()>=10)
            elif key=='independent':
                g=a[a.at_truth&a.fc_sigma.between(125.,450.)]
                # Absolute depth and pre-injection Kp are always reported.
                # Avoid a power claim when too few fainter stars are sensitive.
                conditions[key+' sensitivity '+str(sg)]=bool(len(g)<10 or g.recovered.sum()>=2)
            else:
                conditions[key+' sensitivity '+str(sg)]=bool(a.recovered.sum()>=10)
    emit(RESERVE/'efficiency.csv',pd.DataFrame(results))
    v=dict(registration=ACTIVE,passed=all(conditions.values()),conditions=conditions)
    save(RESERVE/'quality.json',v)
    print(v,flush=True)


def execute():
    t=read(STAGE/'trial.csv')
    output={m:([],[],[])for m in ('unscaled','matched')}
    for i,r in enumerate(t.itertuples()):
        a=load(r.epic)
        nominal=both(a)
        scaled,factor=rescale(a,nominal[1]['fc'])
        for mode,target,scale in [('unscaled',a,1.),('matched',scaled,factor)]:
            rows,analogs,fields=output[mode]
            for sign in (0,1,-1):
                x=inject(target,r.t0,sign*r.amp)if sign else target
                if mode=='unscaled'and sign==0:pair,s=nominal
                else:pair,s=both(x)
                if sign==0:
                    z,h=tails(x,s['fc'])
                    analogs.append(z);fields.extend(h)
                for direction,(v,full)in pair.items():
                    u=dict(epic=r.epic,channel=a.channel,kind=sign,epoch_inj=r.t0,mag=controls()[r.epic].mag,
                         scaling=scale,clean=int(a.keep.sum()),at_truth=bool(s['fc']is not None and s['fc'].ok[r.index_trial]),**v)
                    if full is not None:
                        u['at_z']=s['fc'].z[r.index_trial]
                        u['near']=abs(v['epoch']-r.t0)<=TOL
                        u['shot_sigma']=s['fc'].sd[r.index_trial]
                    u.update(refine(x,u))
                    rows.append(u)
        if i%10==0 or i+1==len(t):print('Scored independent fields',i+1,flush=True)
    cases=[]
    for mode in ('unscaled','matched'):
        rows,analogs,fields=output[mode]
        q,u=record(RESERVE/mode,analogs,fields,rows)
        cases.append(q)
    efficacy(*cases)


if __name__=='__main__':
    if sys.argv[1]=='--plan':plan()
    elif sys.argv[1]=='--check':validate(sys.argv[2])
    else:
        authorize(sys.argv[1])
        execute()
