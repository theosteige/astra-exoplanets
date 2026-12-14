"""Static planning only. No time-series, target-pixel or archive photon calls."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from relay_power import read,count,interval,bkjd,LIMITS,SOURCE
from block19_catalog import sha,emit,pin
ROOT=Path('tmp/fill')
OTHER=Path('tmp/fill_more')
LIMITS[16]=('20171207','20180225')
BETA=[7.826235756968102,.7155722014882191,.06099529454834883,.07785971724978705,.23975991272896455,.1288028629033432,-.08941843898345633]


def sector_time(n,pad):
    src=ROOT/('schedule_'+str(n)+'.json')
    plan=json.loads(src.read_bytes())if src.exists()else json.loads(Path('design/fill/schedule.json').read_bytes())['sectors'][str(n)]
    t=np.array([r['tjd']for r in plan['times']]).reshape((-1,2))+2167.
    assert t[-1,1]-t[0,0]<32. and (np.diff(t.ravel())>0).all()
    return [(a+pad,b-pad)for a,b in t if b-a>2*pad]


def draws(r,k=13):
    a=qmc.Sobol(7,scramble=True,seed=int(r.epic)).random_base2(k)
    lower=max(4.,1.02*r.prv)
    upper=min(100.,.98*r.pem)
    p=lower*(upper/lower)**a[:,0]
    phi=p*a[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*a[:,2])**2)/24.
    earth=(109.076*r.r)**-2*1.e6/(1.+r.blend)
    shared=np.exp(.22*ndtri(a[:,6]))
    noise0=np.hypot(95.,180.*10**(.26*(r.mag-12.)))
    ns=shared*np.exp(.35*ndtri(a[:,4]))
    nk=shared*np.exp(.30*ndtri(a[:,3]))
    nf=shared*np.exp(.30*ndtri(a[:,5]))
    z0=earth*np.sqrt(d*24.*.70/.49)/noise0
    return p,phi,d,z0/nk,z0/ns,earth*np.sqrt(d*24.*.70)/nf


def t_noise(r,s):
    x=r.tm-14.
    # Galactic pole in ICRS, needed only for a broad background bin.
    ra,dec=np.deg2rad([r.ra16,r.dec16])
    b=abs(np.rad2deg(np.arcsin(np.sin(dec)*np.sin(np.deg2rad(27.12825))+
            np.cos(dec)*np.cos(np.deg2rad(27.12825))*np.cos(ra-np.deg2rad(192.85948)))))
    model=np.exp(np.dot([1.,x,max(x,0.)**2,b<22.,b<12.,s>=27,r.dec16<-50.],BETA))
    return model/np.sqrt(.70 if s>55 else 1.)


def reserve():
    r=next(read(Path('design/relay/sample.csv')).itertuples())
    assert r.epic=='212744106' and int(r.tid)==178944100
    p,phi,d,_,z2,z3=draws(r,16)
    nr=count(interval(17),phi,p,d)
    summary=[]
    for label,pad in [('full',0.),('fiducial',.4),('reduced',.95)]:
        windows=sector_time(91,pad)
        nt=count(windows,phi,p,d)
        sigma=t_noise(r,91)
        for rad in (1.,1.6,2.,2.5):
            a=rad**2*z2*np.sqrt(nr)
            b=rad**2*z3*np.sqrt(nt)/sigma
            summary.append(dict(epic=r.epic,tid=r.tid,C17='sealed',sector=91,regime=label,pad_days=pad,
                sectors_days=sum(hi-lo for lo,hi in windows),n=len(p),radius=rad,noise_hour=sigma,
                K2_window=np.mean(nr>=1),K2_two=np.mean(nr>=2),ffi_window=np.mean(nt>=1),ffi_two=np.mean(nt>=2),
                both_window=np.mean((nr>=1)&(nt>=1)),k2z4=np.mean(a>=4.),ffiz4=np.mean(b>=4.),
                both_z4=np.mean((a>=4.)&(b>=4.)),either_z4=np.mean((a>=4.)|(b>=4.)),
                z9_and_both3=np.mean((np.hypot(a,b)>=9.)&(a>=3.)&(b>=3.)),
                z9_multievent=np.mean((np.hypot(a,b)>=9.)&(a>=3.)&(b>=3.)&((nt+nr)>=3)),
                z9_solo=np.mean((np.hypot(a,b)>=9.)&(a>=3.)&(b>=3.)&((nt+nr)==2))))
    x=pd.DataFrame(summary)
    emit(ROOT/'reserve.csv',x)
    print(x[['regime','radius','sectors_days','noise_hour','K2_window','ffi_window','both_window','k2z4','ffiz4','both_z4','z9_multievent','z9_solo']].round(4).to_string(index=False))


def census():
    fields=[]
    for name,src in [('singlefold',ROOT),('additional',OTHER)]:
        location=src/'disposition.csv'
        fallback=Path('design/fill')/('singlefold'if name=='singlefold'else'extension')/'disposition.csv.gz'
        a=read(location if location.is_file()else fallback)
        x=a[a.eligible==True].copy()
        x['origin']=name
        fields.append(x)
    x=pd.concat(fields,ignore_index=True)
    assert len(x)==194 and x.tid.is_unique and x.epic.is_unique
    assert (x.nearest<1050.).all()and (x.nearest>315.).all()
    v=read(Path('findings/singlefold/inventory.csv')).set_index('epic')
    x['previous_sigma']=x.epic.map(v.sigma_fcor)
    x['previous_count']=x.epic.map(v.n_shared)
    return x


def forecasts(r):
    sectors=sorted(map(int,r.geom.split()))
    a=[s for s in sectors if s<=55]
    b=[s for s in sectors if s>55]
    p,phi,d,z1,z2,z3=draws(r)
    discovery=count(interval(r.train),phi,p,d)
    reserve=count(interval(r.test),phi,p,d)
    nobs=np.hypot(95.,180.*10**(.26*(r.mag-12.)))
    # A predictor based solely on stellar magnitude and a separate
    # sensitivity variant using the earlier C5 or C6 discovery scatter.
    past=r.previous_sigma
    factor=(nobs/past if np.isfinite(past)and past>0. else 1.)
    stages={'tglc':a,'late':b,'all':a+b}
    allrows=[]
    for stage,chosen in stages.items():
        if not chosen or (stage=='all'and (not a or not b)):continue
        for label,pad,scale in [('nominal',.4,1.),('adverse',.95,1.30)]:
            nt=np.zeros(len(p));weight=np.zeros_like(nt)
            days=0.
            for s in chosen:
                windows=sector_time(s,pad)
                days+=sum(hi-lo for lo,hi in windows)
                n=count(windows,phi,p,d)
                nt+=n
                weight+=n/(scale*t_noise(r,s))**2
            kr=z2*np.sqrt(reserve)/scale
            kd=z1*np.sqrt(discovery)/scale
            td=z3*np.sqrt(weight)
            q=dict(epic=r.epic,tid=r.tid,scope=stage,regime=label,origin=r.origin,tm=r.tm,train=r.train,test=r.test,
                    mass=r.mass,r=r.r,prv=r.prv,pem=r.pem,blend=r.blend,nearest=r.nearest,stage=' '.join(map(str,chosen)),
                    groups=len(chosen),held=' '.join(map(str,sorted(set(sectors)-set(chosen)))),
                    trials=len(p),TESS_days=days,K2_mag_rms=nobs,K2_prior_scatter=past,K2_prior_n=r.previous_count,
                    mean_hour_ppm=np.mean([scale*t_noise(r,s)for s in chosen]),
                    K2_any=(discovery>0).mean(),K2_one=(discovery==1).mean(),K2_test_any=(reserve>0).mean(),
                    TESS_any=(nt>0).mean(),TESS_multiple=(nt>=2).mean(),
                    geometry=((discovery>0)&(nt>0)&(reserve>0)).mean())
            # Require three or more discovery events, support by both
            # instruments, and a nominally sensitive independent K2 return.
            for label2,rad in [('one',1.),('rocky',1.6),('mid',2.),('small',2.5)]:
                def detect(zk):
                    return (np.hypot(zk,td)*rad**2>=9.)&(np.minimum(zk,td)*rad**2>=3.)&(kr*rad**2>=4.)
                selected=detect(kd)
                any_three=selected&((discovery+nt)>=3)
                q[label2]=np.mean(any_three)
                q['scatter_'+label2]=np.mean(detect(kd*factor)&((discovery+nt)>=3))
                q['pure_pair_'+label2]=np.mean(selected&((discovery+nt)==2))
                q['single_k_'+label2]=np.mean(any_three&(discovery==1)&(kd*rad**2>=5.))
                q['deep_k_'+label2]=np.mean((discovery==1)&(kd*rad**2>=6.)&(kr*rad**2>=5.))
                q['tess_only_repeat_'+label2]=np.mean((nt>=2)&(td*rad**2>=7.)&(kr*rad**2>=5.))
                q['k2test_'+label2]=np.mean(kr*rad**2>=4.)
            q['weight']=.55*q['rocky']+.25*q['mid']+.20*q['small']
            allrows.append(q)
    return allrows


def run():
    x=census()
    records=pd.DataFrame([q for r in x.itertuples()for q in forecasts(r)])
    emit(ROOT/'power.csv.gz',records)
    s=records[records.regime=='nominal']
    print(s.groupby('scope')[['rocky','mid','small','single_k_rocky','pure_pair_small']].agg(['size','mean','max']).round(4))
    for k in ('tglc','late','all'):
        a=s[s.scope==k]
        print(k,len(a))
        cols=['epic','tid','origin','test','tm','r','stage','mean_hour_ppm','rocky','mid','small','single_k_rocky','single_k_small','weight']
        print(a.nlargest(10,'weight')[cols].round(4).to_string(index=False))
        print('Best single K2')
        print(a.nlargest(3,'single_k_small')[cols].round(4).to_string(index=False))


if __name__=='__main__':
    reserve()
    run()
