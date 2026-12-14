"""Analyze possible recurring K2 roll and gap structure on target C6 before release."""
import sys
import numpy as np,pandas as pd
from astropy.timeseries import LombScargle
from sparse_event_search import load,inputs,save,OUT
from sparse_event_kernel import fit,mad,CAD,shape

E=212456147
A=2387.507896
B=2450.4838814
D=.076753380456


def run(digest):
    stars=load(digest)
    train,fc,ss,info=inputs(E,6)
    print(info,flush=True)
    _,u,f,s,gap,flags=fc[0]
    print('Gap around middle',max(u[u<(A+B)/2]),min(u[u>(A+B)/2]))
    flux=[];tests=[];periods=[]
    for label,seq in [('FCOR',fc[0]),('SFF',ss[0])]:
        _,t,y,sigma=seq[:4]
        mask=np.ones(len(t),bool)
        for i,tc in enumerate([A,B]):
            core=abs(t-tc)<.40
            mask&=abs(t-tc)>.09
            bg=core&(abs(t-tc)>.066)
            res=y[core]-np.polyval(np.polyfit(t[bg]-tc,y[bg],1),t[core]-tc)
            for j,x,z in zip(np.where(core)[0],t[core],res):
                flux.append(dict(source=label,event=i,t=x,dt=x-tc,z=-z/sigma,ppm=z,
                                  gap_distance=min(abs(gap-x)),q=(flags[j]if label=='FCOR'else -1)))
        ls=LombScargle(t[mask],np.clip(y[mask],-4*mad(y[mask]),4*mad(y[mask])))
        freq,power=ls.autopower(minimum_frequency=.03,maximum_frequency=11,samples_per_peak=12)
        for lo,hi in [(.03,11.),(.03,.333),(.333,2.),(3.75,4.55),(7.85,8.65)]:
            ok=(freq>=lo)&(freq<=hi)
            k=np.argmax(power[ok])
            periods.append(dict(source=label,min_freq=lo,max_freq=hi,frequency=freq[ok][k],
                               period=1./freq[ok][k],power=power[ok][k]))
        for idx,epoch in enumerate([A,B]):
            for step in (11,12,13):
                for j in range(-180,181):
                    tc=epoch+step*CAD*j
                    if tc<t[0]or tc>t[-1]:continue
                    v=fit(t,y,sigma,tc,D,1,1,3.5)
                    if v:tests.append(dict(source=label,event=idx,cadences=step,offset=j,**v))
    save('quarter',flux);save('quarter_phases',tests);save('quarter_spectrum',periods)
    x=pd.DataFrame(tests)
    rows=[]
    for k,q in x.groupby(['source','event','cadences']):
        base=q[q.offset!=0];v=q[q.offset==0].z.iloc[0]
        near=base[abs(base.offset)<=6]
        rows.append(dict(source=k[0],event=k[1],step=k[2],max_close=near.z.max(),n=len(base),z=v,
                        local_max=base.z.max(),median=base.z.median(),p=(1+sum(base.z>=v))/(len(base)+1)))
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    print(pd.DataFrame(periods).round(4).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
