"""Compare cycle counts conditional on the inspected outer event pair. Discovery arms only."""
from pathlib import Path
from collections import defaultdict
from types import SimpleNamespace
import sys,json
import numpy as np
import pandas as pd
from scipy.stats import qmc,truncnorm
from scipy.special import log_ndtr,logsumexp
from gap_projection import load,precision
from blockedge import split
from block19_kernel import phase,CAD,mad,shape
from joint import win
from fold_rotation import remove
from sparse_event_kernel import duration_reference

CASES={245940514:('unused19',4,8),205961768:('unused19',7,14),
       220591432:('faint19',2,7),213844354:('unused19',6,13),
       203735292:('faint19',2,5),220348689:('unused19',3,9)}
MODES={'soft':(1,False,'soft',1.),'base':(1,False,'full',1.),'curve':(2,False,'hard',1.),
       'drift':(1,True,'soft',1.),'inflated':(1,False,'soft',1.30)}
ROOT=Path('findings/windings')


def inputs(epi):
    area,span,highest=CASES[epi]
    src,audit=load(area)
    r=src.catalog()[epi]
    hit,=[v for v in audit.table('support').to_dict('records') if v['epic']==str(epi) and v['review']and v['sign']==1]
    inv,arms=src.masked(epi)
    assert inv['complete']
    a=hit['epoch'];p=hit['period'];b=a+span*p
    return src,r,inv,arms,SimpleNamespace(a=a,b=b,d=hit['duration'],p=p,span=span,top=highest)


def shuffled(arms,config):
    """Fit the same competing stellar baseline for all windings of a given pair."""
    prepared=[];aux=[]
    for (t,y)in arms:
        mask=np.ones(len(t),bool)
        for n in range(1,config.top+1):
            p=(config.b-config.a)/n
            mask&=abs(phase(t,p,config.a))>1.45*config.d+CAD
        _,z,v=remove(t,y,mask)
        prepared.append((t,z));aux.append(dict(n=len(t),keep=int(mask.sum()),**v))
    return prepared,aux


def terms(arms,cfg,n,degree,rule):
    p=(cfg.b-cfg.a)/n
    holes,_=split(arms)
    for arm,(t,y)in enumerate(arms):
        sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
        for j in range(int(np.ceil((t.min()-cfg.a-.2)/p)),int(np.floor((t.max()-cfg.a+.2)/p))+1):
            center=cfg.a+p*j
            if center<t.min()or center>t.max():continue
            rec=dict(cycle=j,center=center,arm='LR'[arm],anchor=j in (0,n),usable=False,adjacent=0,
               d_before=center-np.max(t[t<=center])if (t<=center).any()else np.nan,
               d_after=np.min(t[t>=center])-center if (t>=center).any()else np.nan)
            w=win(t,y,sig,center,1.9*cfg.d,degree,2.90)
            if w is None:
                yield rec,None
                continue
            ix=np.searchsorted(t,w.x+center-.1*CAD)
            assert np.max(abs(t[ix]-w.x-center))<1.e-7
            marked=np.flatnonzero((holes[arm][0]|holes[arm][1])[ix])
            if rule=='full':k=w.K
            else:k=precision(w.K,marked,3.*w.sig**2 if rule=='soft'else np.inf)
            h=shape(w.x,cfg.d);q=h@k@h
            rec.update(usable=True,adjacent=int(np.sum(h[marked]>.08)),cadences=int((h>.08).sum()),
                info=q,at_clock=(-h@k@w.y/np.sqrt(q)) if q>1.e-20 else np.nan)
            yield rec,(w.x,k,k@w.y)


def normalized(values):
    return values-logsumexp(values)


def chord_weights(cfg,per,width,r):
    # The reference radius is fixed a priori, independent of the depth fit.
    ratio=width/duration_reference(per,r)/(1.+1.6/(r.r*109.076))
    sine=np.sqrt(1.-np.linspace(.025,.925,19)**2)
    chord=logsumexp(-.5*(np.log(ratio[:,None]/sine)/.18)**2,axis=1)-np.log(len(sine))
    return ratio,chord


def fit(r,arms,cfg,n,mode,m=14):
    degree,_,rule,scale=MODES[mode]
    base=(cfg.b-cfg.a)/n
    sobol=qmc.Sobol(4,scramble=True,seed=r.epic).random_base2(m)
    offsets=(sobol[:,:2]-.5)*.84*cfg.d
    delta=offsets[:,1]-offsets[:,0]
    epoch=cfg.a+offsets[:,0];period=base+delta/n
    width=cfg.d*np.exp(np.log(.53)+np.log(1.76/.53)*sobol[:,2])
    ingress=.04+.34*sobol[:,3]
    # Positive half-normal depth prior. Marginalize the linear amplitude exactly.
    sd=7000.
    num=np.zeros(len(width));den=np.full(len(width),sd**-2)
    records=[]
    for rec,w in terms(arms,cfg,n,degree,rule):
        item=dict(epic=r.epic,mode=mode,n=n,period=base,**rec)
        records.append(item)
        if w is None:continue
        x,k,ky=w
        dt=offsets[:,0]+(rec['cycle']/n)*delta
        ix=abs(x)<=np.max(abs(dt))+.5*(np.max(width)+CAD)
        if not np.any(ix):continue
        h=shape(x[None,ix]-dt[:,None],width[:,None],ingress[:,None])
        num-=h@ky[ix]/scale**2
        den+=np.sum(h*(h@k[ix][:,ix]),axis=1)/scale**2
    if sum(t['usable']and t['anchor']for t in records)!=2:
        return records,None,None
    se=den**-.5;z=num*se
    ell=.5*z*z+log_ndtr(z)+np.log(2.*se/sd)
    neg=.5*z*z+log_ndtr(-z)+np.log(2.*se/sd)
    ratio,chord=chord_weights(cfg,period,width,r)
    # If the intrinsic period prior is log-flat, random phase and
    # transit geometry contribute two more powers, and endpoints -> P
    # contributes 1/n. The truncation to an observed pair is explicit.
    geom=chord-(8./3.)*np.log(period/(cfg.b-cfg.a))-np.log(n)
    score=ell+geom
    wt=np.exp(normalized(score))
    rng=np.random.default_rng(10*r.epic+n)
    count=1024
    jj=np.searchsorted(np.cumsum(wt),(np.arange(count)+rng.random())/count)
    dep=truncnorm.ppf(rng.random(count),-z[jj],np.inf,loc=num[jj]/den[jj],scale=se[jj])
    samples=np.column_stack([epoch[jj],period[jj],width[jj],ingress[jj],dep])
    assert np.isfinite(samples).all()
    row=dict(epic=r.epic,mode=mode,n=n,period=base,used=sum(t['usable']for t in records),
             additional=sum(t['usable']and not t['anchor']for t in records),
             extra_z=' '.join('%.2f'%t.get('at_clock',np.nan)for t in records if not t['anchor']),
             peak_z=z.max(),log_rank=logsumexp(score)-np.log(len(wt)),
             log_inverse=logsumexp(neg+geom)-np.log(len(wt)),
             log_equal=logsumexp(ell+chord)-logsumexp(chord),
             log_shape_flat=logsumexp(ell)-np.log(len(wt)),eff=1./np.sum(wt**2))
    return records,row,samples


def project(r,cfg,inv,row,samples):
    start=inv['left'];end=inv['right']
    a,p,d,g,h=samples.T
    radius=r.r*109.076*np.sqrt(h/1.e6)
    period=np.median(p);j=int(np.round((.5*(start+end)-np.median(a))/period))
    t=a+j*p
    expected=np.rint((end-start)/period).astype(int)
    covered=np.sum([((a+k*p-.5*d>=start+.25)&(a+k*p+.5*d<end-.25)).astype(int)
                    for k in range(j-4,j+5)],axis=0)
    row.update(optimistic=float(np.mean((r.prv<=p)&(p<=r.pem))),
               conservative=float(np.mean((r.prg<=p)&(p<=r.pmg))),
               epoch_interior=j,any_forecast=np.mean(covered>0),mean_forecasts=np.mean(covered),
               radius_le_16=np.mean(radius<=1.6),radius_le_25=np.mean(radius<=2.5))
    for name,var in [('p',p),('a',a),('d',d),('h',h),('r',radius),('t',t)]:
        for label,q in zip(('16','50','84'),np.quantile(var,[.16,.5,.84])):row[name+label]=q
    return row


def run(epi,m):
    src,r,inv,arms,cfg=inputs(epi)
    root=ROOT/str(epi);root.mkdir(parents=True,exist_ok=True)
    drift,diagnostics=shuffled(arms,cfg)
    out=[];results=[];keep=[]
    for mode,(_,detrend,_,_)in MODES.items():
        for n in range(1,cfg.top+1):
            records,v,samples=fit(r,drift if detrend else arms,cfg,n,mode,m)
            out.extend(records)
            if v is None:continue
            results.append(project(r,cfg,inv,v,samples))
            if mode=='soft':
                a=pd.DataFrame(samples,columns=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm'])
                a.insert(0,'n',n);keep.append(a)
    data=pd.DataFrame(results)
    assert len(data)==cfg.top*len(MODES)
    for key in ('rank','inverse','equal','shape_flat'):
        data['w_'+key]=data.groupby('mode')['log_'+key].transform(lambda s:np.exp(normalized(s.to_numpy())))
    fields=['mode','n','p50','h50','r50','t50','any_forecast','mean_forecasts','w_rank','w_equal','w_shape_flat','eff']
    print(epi,cfg,'interior edges',inv['left'],inv['right'])
    print(data.sort_values('w_rank',ascending=False).groupby('mode').head(2)[fields].round(5).to_string(index=False))
    src.emit(root/'models.csv',data)
    src.emit(root/'centers.csv',pd.DataFrame(out))
    src.emit(root/'rotation.csv',pd.DataFrame(diagnostics))
    src.emit(root/'posterior.csv.gz',pd.concat(keep,ignore_index=True))
    meta=dict(epic=epi,arm='C'+str(r.train),first=cfg.a,second=cfg.b,seed_period=cfg.p,seed_duration=cfg.d,
              trial_cycles=cfg.top,visible_only=True,unread_interval=[inv['left'],inv['right']],
              samples_per_winding=2**m,source_digest=r.receipt['sha256'],full_digest=r.receipt['raw'])
    src.pin(root/'inputs.json',(json.dumps(meta,indent=2)+'\n').encode())


if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 14)
