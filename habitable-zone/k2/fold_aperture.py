"""Exploratory two-sign check at all 116 retained C5 and C18 clocks."""
import csv
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.linalg import solve
from scipy.interpolate import BSpline
from coherent_stress import SEAL
from coherent_data import authorize,expected,roster,original,scale
from search import phase,CAD,mad
from precision_stress import fit,epochs,aggregate
from nearby_catalog import pin
from acquire import D,sha,stamp
import pdc

ROOT=Path('findings/coherent')
OUT=ROOT/'apertures'
SURVEY='71c952e7b36588bc6a6bdd06270ba6cd3dc0a4ad509fb9f5594b78ac904b28d2'
PLAN=OUT/'method.json'
ARCHIVE=ROOT/'sha256.json'
EXISTING=(211718187,211410771)


def emit(key,rows,compress=False):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.11g',lineterminator='\n').encode()
    if compress:pin(OUT/(key+'.csv.gz'),gzip.compress(b,mtime=0))
    else:pin(OUT/(key+'.csv'),b)


def verify():
    authorize(SEAL)
    assert sha(ARCHIVE.read_bytes())==SURVEY
    for name,expected_sha in json.loads(ARCHIVE.read_bytes()).items():
        assert sha(Path(name).read_bytes())==expected_sha
    specs=pd.read_csv(ROOT/'leaders.csv')
    assert len(specs)==116 and len(specs[specs.sign==1])==30
    assert set(specs.sign)=={1,-1}
    assert len(roster())==302
    meta=pd.read_csv(D/'pdc_inputs.csv')
    inventory={}
    for e in specs.epic.unique():
        assert roster()[e].train==(5,18)and roster()[e].test==(16,)
        for c in (5,18):
            z=meta[(meta.epic==e)&(meta.code==c)]
            assert len(z)==1
            inventory[e,c]=z.iloc[0]
    return specs,inventory


def register():
    specs,inv=verify()
    files=['fold_aperture.py','precision_stress.py','pdc.py','design/pdc_inputs.csv','design/pdc.json',str(ARCHIVE)]
    doc=dict(utc=stamp(),label='Exploratory repeat of selected C5 and C18 discovery windows only',
             survey=SURVEY,split=SEAL,control_hosts=EXISTING,
             inputs={key:sha(Path(key).read_bytes())for key in files},
             rows=len(specs),dim=30,bright=86,stars=len(specs.epic.unique()),visits=len(inv),
             allowed=[5,18],forbidden='All other observations. No held-out data or TESS in this check.',
             selection='The exact exploratory screen is in fold_aperture.screen. It designates no automatic test.')
    if PLAN.exists():doc['utc']=json.loads(PLAN.read_bytes())['utc']
    pin(PLAN,(json.dumps(doc,indent=2)+'\n').encode())
    print(len(inv),len(specs),sha(PLAN.read_bytes()))


def read(e,c,receipt,masked):
    if e not in roster()or c not in (5,18):raise ValueError('Wrong campaign or target')
    assert e==receipt.epic and c==receipt.code
    x,meta=pdc.load(e,c)
    assert meta['sha256']==receipt.sha256 and meta['channel']==receipt.channel
    t=x['TIME'].astype(float)
    ok=np.isfinite(t);t=t[ok]
    q=x['SAP_QUALITY'][ok].astype(int)
    raw,flags,resets=original(e,c)
    fields={}
    for src,col in [('PDC','PDCSAP_FLUX'),('SAP','SAP_FLUX')]:
        f=x[col][ok].astype(float)
        good=(q==0)&np.isfinite(f)&(f>0)
        fields[src]=np.where((f>0)&np.isfinite(f),(f/np.median(f[good])-1.)*1.e6,np.nan)
    keep=q==0
    for src,name in [('FCOR','FCOR'),('SFF','K2SFF')]:
        a,b=raw[name]
        delta,j=cKDTree(a[:,None]).query(t[:,None])
        match=delta<.0001
        assert len(np.unique(j[match]))==match.sum()
        fields[src]=np.where(match,b[j],np.nan)
        if name=='FCOR':keep&=match&(flags[j]==0)
    pos=np.column_stack([x[v][ok].astype(float)for v in ('POS_CORR1','POS_CORR2')])
    ref=keep&np.all(np.isfinite(pos),axis=1)
    if ref.sum()<100:
        loc=np.full_like(pos,np.nan)
    else:
        med=np.median(pos[ref],axis=0)
        q95=np.quantile(abs(pos[ref]-med),.98,axis=0)
        # Principal roll and cross-roll directions from the target telemetry.
        _,V=np.linalg.eigh(np.cov(np.clip(pos[ref]-med,-q95,q95).T))
        loc=(pos-med)@V[:,::-1]
    for h in masked[(masked.epic==e)&(masked.campaign==c)].itertuples():
        keep&=abs(t-h.center)>.67*h.duration+.64*CAD
    a=scale(t[keep],fields['FCOR'][keep])if keep.sum()>50 else np.nan
    return t,fields,loc,keep,a


def protected(t,V):
    use=np.ones(len(t),dtype=bool)
    for trial in V:
        use&=abs(phase(t,trial['p']/2.,trial['first']))>max(.17,1.70*trial['d'])
    return use


def spline_knots(x,lo,hi,n):
    a=np.r_[np.repeat(lo,3),np.linspace(lo,hi,n+1),np.repeat(hi,3)]
    return BSpline.design_matrix(np.clip(x,lo,hi),a,3).toarray()


def local_spline(t,f,pos,valid,learn,tc,focus):
    ids=np.flatnonzero((abs(t-tc)<=6.)&valid)
    working=learn[ids]
    result=np.full(len(t),np.nan)
    if working.sum()<90:return result
    a=t[ids]-tc
    roll=pos[ids,0];cross=pos[ids,1]
    U=spline_knots(a,-6.,6.,14)
    lower,upper=np.quantile(roll[working],[0.,1.])
    if upper-lower<.01:return result
    v=spline_knots(roll,lower,upper,11)[:,:-1]
    C=cross-np.polyval(np.polyfit(roll[working],cross[working],2),roll)
    C=C/max(mad(C[working]),.002)
    X=np.column_stack([U,v,v*(a/6.)[:,None],v*C[:,None],C,C*C])
    penalty=np.diag(np.r_[np.full(U.shape[1],1.e-5),np.full(v.shape[1],2.e-5),
                            np.full(v.shape[1],.003),np.full(v.shape[1],.01),.001,.003])
    weight=working.astype(float)
    Y=f[ids]
    for _ in range(5):
        matrix=(X.T*weight)@X+penalty
        beta=solve(matrix,(X.T*weight)@Y,assume_a='pos',check_finite=False)
        resid=Y-X@beta
        weight=working/(1.+(resid/(4.*max(mad(resid[working]),75.)))**4)
    selected=focus[ids]
    baseline=(X@beta)[selected]
    result[ids[selected]]=(Y[selected]-baseline)/(1.+baseline*1.e-6)
    return result


def neighbors(t,f,pos,valid,learn,focus):
    grid=np.column_stack([t/3.2,pos[:,0]/.07,pos[:,1]/.018])
    out=np.full(len(t),np.nan)
    obs=np.flatnonzero(valid&focus)
    ref=np.flatnonzero(learn)
    if len(ref)<130 or len(obs)==0:return out
    distance,index=cKDTree(grid[ref]).query(grid[obs],k=128,workers=1)
    for a,j in enumerate(obs):
        ids=ref[index[a]]
        n=np.flatnonzero(abs(t[ids]-t[j])>.20)[:80]
        if len(n)<65:continue
        ids=ids[n]
        T,R,C=((grid[ids]-grid[j])/max(.20,distance[a,n[-1]]*.60)).T
        X=np.column_stack([np.ones(len(T)),T,R,C,T*T,R*R,C*C,R*C,R*T,C*T])
        Y=f[ids]
        kern=np.exp(-.5*(T*T+R*R+C*C))
        penalty=np.diag(np.r_[0.,np.repeat(3.e-7,3),np.repeat(2.e-5,6)]*kern.sum())
        w=kern.copy()
        for _ in range(4):
            XC=X.T*w
            coeff=solve(XC@X+penalty,XC@Y,assume_a='pos',check_finite=False)
            residual=Y-X@coeff
            w=kern/(1.+(residual/(3.7*max(75.,mad(residual))))**4)
        out[j]=(f[j]-coeff[0])/(1.+coeff[0]*1.e-6)
    return out


def test(e,c,V,receipt,masked):
    t,f,p,k,white=read(e,c,receipt,masked)
    valid=k&np.isfinite(f['SAP'])&np.all(np.isfinite(p),axis=1)
    learn=valid&protected(t,V)
    jobs=[]
    union=np.zeros(len(t),dtype=bool)
    for v in V:
        for j in epochs(t,v['first'],v['p']):
            tc=v['first']+j*v['p']
            focus=abs(t-tc)<max(.26,3.15*v['d'])
            union|=focus
            jobs.append((v,j,tc,focus))
    grid=neighbors(t,f['SAP'],p,valid,learn,union)
    meta=dict(epic=e,campaign=c,channel=int(receipt.channel),PDC=receipt.sha256,
              SFF=expected()[e,c]['SFF'],FCOR=expected()[e,c]['FCOR'],n=len(t),
              train=int(learn.sum()),observed=int(union.sum()),floor=white)
    result=[]
    base_noise={}
    for s in ('FCOR','SFF','PDC'):
        use=k&np.isfinite(f[s])
        base_noise[s]=scale(t[use],f[s][use]) if use.sum()>=50 else np.nan
    for v,j,tc,focus in jobs:
        spl=local_spline(t,f['SAP'],p,valid,learn,tc,focus)
        for src,y in [('FCOR',f['FCOR']),('SFF',f['SFF']),('PDC',f['PDC']),('spline',spl),('near',grid)]:
            good=k&np.isfinite(y)
            if sum(focus&good)<10 or not np.isfinite(base_noise.get(src,white)):continue
            z=fit(t[good],y[good],base_noise.get(src,white),tc,v['d'],v['sign'],1,3.)
            if z:result.append(dict(epic=e,campaign=c,index=v['index'],sign=v['sign'],p=v['p'],cycle=j,source=src,**z))
    return result,meta


def screen(row):
    s=row
    outcome=[]
    if s['epic']in EXISTING:outcome.append('reference')
    if s['rp']>2.50 or s['p']<s['prv']or s['p']>s['pem']:outcome.append('stellar')
    if s['forecast_n']<2:outcome.append('geometry')
    for label,z in [('FCOR',5.2),('SFF',3.7),('PDC',1.5),('spline',3.40),('near',3.40)]:
        if s[label+'_n']<3 or not np.isfinite(s[label+'_z'])or s[label+'_z']<z:outcome.append(label)
        elif label!='PDC' and(s[label+'_drop']<1.7 or s[label+'_weakest']< -1.55):
            outcome.append(label+'_single')
    if s['FCOR_weakest']<.60:outcome.append('coverage')
    return ' '.join(outcome)


def summarize(V,records):
    x=pd.DataFrame(records)
    stats=[];audit=[]
    for v in V:
        i=v['index'];r=roster()[v['epic']]
        planned=list(epochs(np.array([3261.,3338.]),v['first'],v['p']))
        row=dict(index=i,epic=v['epic'],sign=v['sign'],p=v['p'],tc=v['first'],d=v['d'],rp=v['rp'],
                 prv=r.prv,pem=r.pem,forecast_n=len(planned),cycles=' '.join(map(str,planned)))
        for label in ('FCOR','SFF','PDC','spline','near'):
            q=x[(x['index']==i)&(x.source==label)]
            h=aggregate(q.to_dict('records'))
            audit.append(dict(index=i,epic=v['epic'],sign=v['sign'],source=label,**h))
            for key in ('n','z','weakest','drop'):
                row[label+'_'+key]=h.get(key,np.nan)
        row['reason']=screen(row)
        row['priority']=not bool(row['reason'])
        stats.append(row)
    emit('source_summary',audit);emit('screen',stats)
    return pd.DataFrame(stats)


def run():
    register()
    specs,inv=verify()
    known=pd.read_csv(ROOT/'known_models.csv')
    records=[];used=[]
    groups=specs.reset_index()
    for index,(e,sub) in enumerate(groups.groupby('epic')):
        for c in (5,18):
            events,meta=test(int(e),c,sub.to_dict('records'),inv[e,c],known)
            records+=events;used.append(meta)
        if (index+1)%20==0:print(index+1,flush=True)
    emit('events',records,True);emit('inputs',used)
    out=summarize(groups.to_dict('records'),records)
    print(out.groupby('sign').priority.agg(['sum','size']))
    print(out[out.priority|out.epic.isin(EXISTING)][['epic','sign','p','rp','FCOR_z','PDC_z','SFF_z','spline_z','near_z','reason']].round(3).to_string(index=False))


if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument('--register',action='store_true')
    if a.parse_args().register:register()
    else:run()
