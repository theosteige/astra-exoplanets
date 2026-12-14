"""Synthetic calendars and previously studied controls for C12. No withheld inputs."""
import json,sys
from collections import defaultdict
from c12_predictive import *
from block19_kernel import phase
from unused19_data import authorize,masked,read,emit,pin,sha,RESULTS
from postunused import SEAL

CONTROLS={211579112:'K2-332 b',211916756:'K2-95 b',247887989:'K2-133 d'}


def simulate(side,factor):
    inv,blocks=masked(EPIC)
    assert inv['left']==LEFT and inv['right']==RIGHT
    t,y=blocks[side]
    start=t[0]+7.35 if side==0 else t[-1]-W-1.20
    end=start+W
    use=(t>start)&(t<end)&(abs(phase(t,15.721180020964,2910.1677197597))>.22)
    assert use.sum()>500
    arr=t[use]-start+A
    depth=3500.*factor
    z=y[use]-depth*shape(arr-TREF,.078,.16)
    return training(arr,z),dict(arm='LR'[side],factor=factor,start=start,end=end,model_depth=depth,
            test_bkjd=TREF,origin=start+TREF-A,n_samples=use.sum())


def synthetic(with_phase=True):
    cases=[];detail=[];off=[];alias=[]
    for side in (0,1):
        for factor in (0.,1.,-1.,2.,-2.):
            obs,meta=simulate(side,factor)
            # Evaluate the full rank on each positive-strong and negative-strong
            # case. The remaining cases test the score without additional ranks.
            evaluate=with_phase and abs(factor)==2.
            summary,common,priors,ev,q=adjudicate(obs,evaluate)
            sr=summary.pop('ranks')
            ref=common[common['mode']=='main'].iloc[0].to_dict()
            cases.append(dict(**meta,**summary,**ref,**(sr or {})))
            detail.append(common.assign(arm=meta['arm'],factor=factor))
            alias.append(priors.assign(arm=meta['arm'],factor=factor))
            if q is not None:off.append(q.assign(arm=meta['arm'],factor=factor))
            print('Trial',side,factor,len(obs.t),round(ref['z'],3),round(ref['rank_dim'],3),
                  round(ref['rank_bright'],3),summary['recovered'],flush=True)
    cases=pd.DataFrame(cases)
    if with_phase:
        emit(LOCK/'synthetic.csv',cases)
        emit(LOCK/'synthetic_modes.csv',pd.concat(detail,ignore_index=True))
        emit(LOCK/'synthetic_weights.csv.gz',pd.concat(alias,ignore_index=True))
        emit(LOCK/'synthetic_offsets.csv.gz',pd.concat(off,ignore_index=True))


def known():
    q=read(RESULTS/'known.csv')
    out=[]
    for e,name in CONTROLS.items():
        hit,=q[(q['sample']=='native')&(q.epic==str(e))&(q.name==name)&(q.sign==1)].to_dict('records')
        p,a=hit['p'],hit['e']
        inv,blocks=masked(e)
        for label,(t,y)in zip('LR',blocks):
            for j in range(int(np.ceil((min(t)-a)/p)),int(np.floor((max(t)-a)/p))+1):
                tc=a+j*p
                z=t-tc+TREF
                use=(z>A)&(z<B)
                if use.sum()<=100:continue
                for sg in (1,-1):
                    obs=training(z[use],sg*y[use])
                    fc=forecasts()
                    ll=measure(obs,fc)
                    out.append(dict(epic=e,name=name,arm=label,epoch=tc,sign=sg,points=int(use.sum()),
                        log_dim=ll['rank'][0],log_bright=ll['rank'][1],**fixed(obs,fc)))
    df=pd.DataFrame(out)
    for hit in df[df.sign==1].itertuples():
        inverse=df[(df['name']==hit.name)&(df.epoch==hit.epoch)&(df.sign==-1)].iloc[0]
        assert np.isclose(hit.z,-inverse.z)and np.isclose(hit.log_dim,inverse.log_bright)
    print('Published centers',len(df)//2,'positive z > 3',int(sum((df.sign==1)&(df.z>=3.))),
          'negative z > 3',int(sum((df.sign==-1)&(df.z>=3.))),flush=True)
    emit(LOCK/'published.csv',df)


if __name__=='__main__':
    authorize(SEAL)
    if '--quick'in sys.argv:synthetic(False)
    else:known();synthetic(True)
