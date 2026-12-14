"""Window and alias study from the static calendar only, without true exposures."""
from pathlib import Path
from scipy.special import ndtri
from scipy.stats import qmc
import numpy as np
import pandas as pd
from relay_power import HERE,interval,count,times,read


KEYS=('212744106','212817431')
RADII=(1.6,2.5)
QT=(.1,.5,.9)


def candidate(r,files):
    sectors,visits=times(r,files)
    assert len(sectors)==1 and int(r.train)==6 and int(r.test)==17
    k=interval(6)
    test=interval(17)
    t=visits[0]
    a=qmc.Sobol(7,scramble=True,seed=int(r.epic)).random_base2(14)
    lower=max(4.,1.02*r.prv);upper=min(100.,.98*r.pem)
    p=lower*(upper/lower)**a[:,0]
    epoch=p*a[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*a[:,2])**2)/24.
    earth=(109.076*r.r)**-2*1.e6/(1.+r.blend)
    nk=count(k,epoch,p,d);nt=count(t,epoch,p,d);nr=count(test,epoch,p,d)
    noise1=np.hypot(95.,180.*10**(.26*(r.mag-12.)))
    noise3=np.hypot(65.,220.*10**(.255*(r.tm-10.)))
    shared=np.exp(.22*ndtri(a[:,6]))
    z1=earth*np.sqrt(d*24.*.70/.49)/(noise1*shared*np.exp(.30*ndtri(a[:,3])))
    z2=earth*np.sqrt(d*24.*.70/.49)/(noise1*shared*np.exp(.35*ndtri(a[:,4])))
    z3=earth*np.sqrt(d*24.*.78)/(noise3*shared*np.exp(.30*ndtri(a[:,5])))
    output=[];all_clocks=[]
    for rad in RADII:
        zk,zt,zr=[sig*rad**2*np.sqrt(n)for sig,n in [(z1,nk),(z3,nt),(z2,nr)]]
        disc=(np.hypot(zk,zt)>=8.)&(np.minimum(zk,zt)>=3.)
        good=disc&(zr>=4.)
        pairs=(nk==1.)&(nt==1.)
        m=disc&pairs
        multi=disc&(nk>=2.)&(nt>=1.)
        assert np.any(m)
        record=dict(epic=r.epic,tid=r.tid,radius=rad,total=len(p),discovery=int(disc.sum()),
              signal_and_return=int(good.sum()),pure_pair=int(m.sum()),multi_k=int(multi.sum()),
              multi_t=int((disc&(nt>=2.)).sum()),single_detected_and_return=int((good&pairs).sum()),
              multiple_detected_and_return=int((good&multi).sum()),true_two_series=np.mean((nk>=1)&(nt>=1)),
              probability=np.mean(good),no_prediction=np.mean(nr[disc]==0),
              multiple_k_given_disc=np.mean(nk[disc]>=2.),pair_given_disc=np.mean(m[disc]),
              pair_given_success=np.mean(pairs[good]))
        # A deterministic single event in each campaign. Every admissible
        # integer cycle count reproduces both dates prior to timing jitter.
        def lone(windows):
            events=np.full(m.sum(),np.nan)
            for lo,hi in windows:
                center=epoch[m]+p[m]*np.ceil((lo+.5*d[m]-epoch[m])/p[m])
                here=center<=hi-.5*d[m]
                assert np.all(~np.isfinite(events[here]))
                events[here]=center[here]
            assert np.isfinite(events).all()
            return events
        e1=lone(k);e2=lone(t)
        true=p[m];dur=d[m];delta=e2-e1
        cycles=np.rint(delta/true).astype(int)
        assert np.max(np.abs(delta/cycles-true))<1.e-9
        arr=[]
        for j in range(len(true)):
            n=np.arange(int(np.ceil(delta[j]/upper)),int(np.floor(delta[j]/lower))+1)
            aliases=delta[j]/n
            keep=(count(k,e1[j],aliases,dur[j])==1)&(count(t,e1[j],aliases,dur[j])==1)
            aliases=aliases[keep];n=n[keep]
            true_id=n==cycles[j]
            assert true_id.sum()==1
            nw=count(test,e1[j],aliases,dur[j])
            # Phase prior uniform within the orbit, log-uniform period.
            # The mapping from period to the second time has Jacobian n.
            weights=1./(n*aliases**2)
            weights/=weights.sum()
            ret_start,ret_end=test[0]
            trial=e1[j]+aliases*np.ceil((ret_start+.5*dur[j]-e1[j])/aliases)
            visible=nw>0
            valid=bool(visible[true_id][0])
            reference=trial[true_id][0]
            center=(reference-e1[j])/delta[j]
            q1=zk[m][j];q2=zt[m][j]
            # Approximate trapezoid regression precision in days, with
            # cadence smearing and a five-minute systematic timing floor.
            def err(q,cad):
                ingress=np.hypot(.11*dur[j],cad)
                return np.hypot(np.sqrt(.5*dur[j]*ingress)/q,5./1440.)
            s1=err(q1,.02043348);s2=err(q2,1./180.)
            sd_p=np.hypot(s1,s2)/cycles[j]
            pred=np.sqrt(((1.-center)*s1)**2+(center*s2)**2+(7.5/1440.)**2)
            cell=abs(trial-reference)<max(dur[j]*.5,2.*pred)
            # For these long-period cases every true visible return has at
            # most two transits. Include all alias windows when counting risk.
            trials=int(nw.sum())
            zcrit=-ndtri(.001/max(1.,2.*trials))
            arr.append(dict(epic=r.epic,radius=rad,q1=q1,q2=q2,d=dur[j],p=true[j],cycles=cycles[j],
                 aliases=len(n),known_support=int(visible.sum()),visible_mass=weights[visible].sum(),
                 true_mass=weights[true_id][0],true_window_mass=weights[cell&visible].sum()if valid else np.nan,
                 effective=1./(weights@weights),sd_p_min=sd_p*1440.,sd_return_min=pred*1440. if valid else np.nan,
                 duration_min=dur[j]*1440.,zcrit=zcrit,zhold=zr[m][j],trials=trials,return_seen=int(valid)))
        df=pd.DataFrame(arr)
        all_clocks+=arr
        for val in ('aliases','known_support','effective','true_mass','true_window_mass','visible_mass','sd_p_min','sd_return_min','duration_min','zcrit','trials'):
            for quantile in QT:record[val+'_'+str(int(quantile*100))]=df[val].quantile(quantile)
        record['pair_any_visible']=df.return_seen.mean()
        record['pair_nominal_trial_power']=np.mean(df.zhold>=df.zcrit)
        output.append(record)
    return output,all_clocks


def run():
    x=read(HERE/'static.csv');files=read(HERE/'tess.csv')
    selected=x[x.epic.isin(KEYS)]
    assert len(selected)==2 and selected.usable.all()
    result=[];detail=[]
    for r in selected.itertuples():
        rows,cases=candidate(r,files)
        result+=rows;detail+=cases
    q=pd.DataFrame(result);out=pd.DataFrame(detail)
    q.to_csv(HERE/'precision.csv',index=False,float_format='%.14g')
    out.to_csv(HERE/'alias_cases.csv',index=False,float_format='%.14g')
    print(q[['epic','radius','discovery','signal_and_return','pure_pair','multiple_k_given_disc','pair_given_success',
       'pair_any_visible','aliases_50','aliases_90','true_window_mass_50','sd_return_min_50','sd_return_min_90','zcrit_50','pair_nominal_trial_power']].round(3).to_string(index=False))


if __name__=='__main__':run()
