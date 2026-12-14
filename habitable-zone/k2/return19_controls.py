"""Pre-release tests on published C5 controls and synthetic streams only."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from acquire import sha
from pdc import disk,retrieve_pdc
from coherent_data import offline
from nearby_catalog import pin
from return19_catalog import DEST
from return19_score import prepare,summary,evaluate,closest,deletion,NOMINAL,shape,CAD,forecast
from tail19_data import FOLD
from tail19_power import CASES,LABELS

POSITIVES={211331236,211916756,211579112}


def draws(e):
    x=pd.read_csv(FOLD/'power'/f'draws_{e}.csv.gz')
    return forecast(x[LABELS].to_numpy(),e)


def positives(adjust=False):
    ref=pd.read_csv(FOLD/'controls.csv')
    old=pd.read_csv('design/history.csv')
    mast=pd.read_csv('design/pdc_inputs.csv')
    stars=pd.read_csv('design/everest/sample.csv')
    rows=[]
    for e in sorted(POSITIVES):
        p,m=disk(e,5)
        assert p.is_file() and m.is_file()
        meta=retrieve_pdc(e,5)
        assert meta['sha256']==mast[(mast.epic==e)&(mast.code==5)].sha256.item()
        with np.load(p,allow_pickle=False)as h:d={k:h[k]for k in h.files}
        raw=d['TIME'];times=np.interp(np.arange(len(raw)),np.flatnonzero(np.isfinite(raw)),raw[np.isfinite(raw)])
        r=stars[stars.epic==e].r.item()
        for row in ref[ref.epic==e].itertuples():
            radius=old[(old.default_flag==1)&(old.pl_name==row.name)].pl_rade.item()
            depth=1.e6*(radius/(109.076*r))**2
            for i in range(0,120):
                c=row.epoch+row.period*i
                if c>times[-1]:break
                k=np.argmin(abs(times-c))
                if k<177 or k+178>len(times):continue
                seg=slice(k-177,k+178)
                x={key:v[seg]for key,v in d.items()}
                samples=np.column_stack([c+np.linspace(-.008,.008,16),np.full(16,row.duration),
                                         np.full(16,.13),np.full(16,depth)])
                interval=times[k-177]-.5*CAD,times[k+177]+.5*CAD
                for mode in ['PDCSAP','SAP']:
                    meas=prepare(x,mode,adjust=adjust)
                    tag=dict(epic=e,name=row.name,cycle=i,tc=c,duration=row.duration,depth=depth,
                            source=mode,sha256=meta['sha256'])
                    if meas is None:
                        rows.append(dict(**tag,good=False));continue
                    v=evaluate(meas,samples,interval)
                    test=summary(meas,v);cross=closest(meas,v,samples)
                    rows.append(dict(**tag,good=True,**test,removed_z=cross['worst'],peak=cross['peak_share']))
    return rows


def artificial():
    rng=np.random.default_rng(1219812)
    t=NOMINAL[0]+(.5+np.arange(355))*CAD
    q=np.zeros(len(t),int);q[8::14]=1048576;q[7::16]=262144
    x=np.mod(np.arange(355),12)/12.
    y=1.e6+700.*np.sin(t*4.)+rng.normal(0.,310.,len(t))
    d=dict(TIME=t,SAP_QUALITY=q,POS_CORR1=x,POS_CORR2=rng.normal(0.,.01,len(t)),
           PDCSAP_FLUX=y,SAP_FLUX=y+11000.*x,PDCSAP_FLUX_ERR=np.full(len(t),300.))
    out=[]
    for e in CASES:
        samples=draws(e)
        c,width,r,depth=np.median(samples,axis=0)
        h=shape(t-c,width,r)*depth
        for mode in ('PDCSAP','SAP'):
            for sg in (1,-1):
                a=prepare(d,mode,injection=sg*h)
                val=evaluate(a,samples)
                k,l=(val.dip,val.rise)if sg==1 else(val.rise,val.dip)
                out.append(dict(epic=e,source=mode,sign=sg,score=k.value,other=l.value,
                                phase_rank=k.rank,z=k.z,support=val.usable.mean()))
                assert k.value>l.value and k.z>2.5
                # Verify the deletion formula against explicit nuisance refits.
                cen=np.array([c,width,r,depth])
                dc=deletion(a,cen)
                template=shape(a.t-c,width,r)
                z=[]
                for j in np.flatnonzero(template>.1):
                    g=np.arange(len(a.t))!=j
                    v=template[g]-a.Q[g]@np.linalg.lstsq(a.Q[g],template[g],rcond=None)[0]
                    z.append(-(v@a.y[g])/np.linalg.norm(v)/a.sigma)
                assert np.isclose(dc['worst'],min(z),atol=1.e-7)
    return out


def main():
    sys.addaudithook(offline)
    g=pd.DataFrame(artificial())
    print(g.round(3).to_string(index=False),flush=True)
    x=pd.DataFrame(positives())
    y=pd.DataFrame(positives(True))
    for name,df in [('synthetic',g),('positive',x),('adjusted',y)]:
        pin(DEST/(name+'.csv'),df.to_csv(index=False,lineterminator='\n',float_format='%.11g').encode())
    x['preferred']=x.score>x.rise;x['strong']=(x.z>3.)&x.preferred
    print(x.groupby(['name','source']).agg(n=('epic','size'),eligible=('good','sum'),supported=('support','mean'),
          preferred=('preferred','sum'),strong=('strong','sum'),median_z=('z','median')).round(3).to_string())


if __name__=='__main__':main()
