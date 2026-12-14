"""Re-evaluate approximate timing scatter at the actual K2 campaign midpoints."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from singlefold_data import authorize,inputs,roster
from singlefold_kernel import shape
from singlefold_search import OUT
from nearby_catalog import pin
from precision_stress import epochs

MID={16:3302.,17:3380.,18:3444.}
SHORTLIST=(211894013,211597295,212694315)


def cov(t,s,ep,p,d,depth):
    info=np.zeros((2,2));step=1.e-5
    for k in epochs(t,ep,p):
        dt=t-(ep+k*p);x=dt[np.abs(dt)<max(.24,3.*d)]
        if len(x)<8:continue
        slope=depth*(shape(x+step,d)-shape(x-step,d))/(2.*step*s)
        B=np.column_stack([np.ones_like(x),x/d])
        der=slope-B@np.linalg.lstsq(B,slope,rcond=None)[0]
        info+=(der@der)*np.outer([1.,k],[1.,k])
    return np.linalg.inv(info)


def run(digest):
    authorize(digest)
    old=pd.read_csv(OUT/'sensitivity.csv')
    led=pd.read_csv(OUT/'leaders.csv')
    df=led.merge(old[['epic','sign','projected_cycle','projected_width_hr']],on=['epic','sign'],validate='one_to_one')
    rows=[]
    for e,group in df.groupby('epic'):
        r=roster()[int(e)]
        _,fc,_,_=inputs(e,r.train[0])
        for _,v in group.iterrows():
            M=cov(fc[0][1],fc[0][3],v['first'],v.p,v.d,v.FCOR_depth)
            sd=lambda j:24.*np.sqrt(np.array([1.,j])@M@np.array([1.,j]))
            j=int(np.rint((MID[r.test[0]]-v['first'])/v.p))
            assert np.isclose(sd(v.projected_cycle),v.projected_width_hr,rtol=1.e-7)
            rows.append(dict(epic=e,tid=r.tid,sign=v.sign,p=v.p,first=v['first'],duration=v.d,
                train=r.train[0],return_campaign=r.test[0],old_cycle=int(v.projected_cycle),
                old_scatter_hr=v.projected_width_hr,revised_mid=MID[r.test[0]],cycle=j,
                scatter_hr=sd(j),change_pct=100.*(sd(j)/v.projected_width_hr-1.)))
    table=pd.DataFrame(rows)
    pin(OUT/'corrected_scatter.csv',table.to_csv(index=False,lineterminator='\n',float_format='%.11g').encode())
    print('Rows',len(table),'changed',(table.old_cycle!=table.cycle).sum(),'range',table.change_pct.min(),table.change_pct.max())
    print(table[(table.sign==1)&table.epic.isin(SHORTLIST)].to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
