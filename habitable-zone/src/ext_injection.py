"""K2-only synthetic dimming and brightening tests on the K2-242 field.

K2-242 is the control that also spans both TESS sectors. These injections
are added to already extracted flux. They calibrate the timing and baseline
statistic only. The noise scaling is the background-limited approximation.
"""
from ext_score import *
def run():
    clock=Clock(posterior())
    i=152701771
    old=load_control(i)
    mags={q['tic']:q['mag']for q in fields()}
    alpha=10**(.4*(mags[TIC]-mags[i]))
    templates=clock.z
    rng=np.random.default_rng(178927572)
    records=[]
    for row,u in enumerate(np.linspace(-.5*clock.period,.5*clock.period,201,endpoint=False)):
        a=int(rng.integers(len(templates.T)))
        noise={sec:dict(c,prf=1.+alpha*(c['prf']-1.))for sec,c in old.items()}
        shape0={sec:np.zeros_like(c['t'])for sec,c in old.items()}
        for sec,c,j,tc in scheme(clock,noise,u):
            ix=abs(c['t']-tc)<.16
            shape0[sec][ix]+=specific(templates[:,a:a+1],j,c['t'][ix]-tc,c['exp'][ix],tc-u).ravel()*1.e-6
        y=[]
        for sign in [0,1,-1]:
            mod={sec:dict(c,prf=c['prf']-sign*shape0[sec])for sec,c in noise.items()}
            y.append(trial(clock,mod,delta=u))
        if min(k['n']for k in y)<2:continue
        base,pos,neg=y
        records.append(dict(row=row,draw=a,shift=u,n=base['n'],expected=base['expected_z'],blank=base['z'],
             transit=pos['z'],bright=neg['z'],gain=(pos['z']-neg['z'])/(2.*base['expected_z']),
             signed_discrepancy=pos['z']+neg['z']-2.*base['z']))
    out=pd.DataFrame(records)
    print('count',out.groupby('n').size().to_dict())
    print('scale',round(alpha,4))
    print(out[['expected','blank','transit','bright','gain','signed_discrepancy']].describe().round(4))
    print('z>=3 rates',round(np.mean(out.transit>=3.),4),round(np.mean(out.bright<=-3.),4))
    assert np.quantile(abs(out.signed_discrepancy),.95)<1.e-6
    assert .88<out.gain.mean()<1.12
    out.to_csv(HERE/'injection.csv',index=False,float_format='%.11g')
if __name__=='__main__':run()
