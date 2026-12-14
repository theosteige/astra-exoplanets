"""Broad S71/S72 coverage and white-noise sensitivity using forecasts only."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from block19_catalog import emit
from coherent_data import offline
import sys

HERE=Path('findings/fill_return')
def run():
    a=pd.read_csv(HERE/'orbit.csv.gz')
    t=a.epoch_bkjd.values;p=a.period_d.values;d=a.duration_d.values
    h=pd.read_csv('findings/fill/inventory.csv')
    s=h[(h.epic==211407372)&(h['mode']=='main')]
    assert set(s.sector)=={7,34,45,46}
    noise=float(s.hourly.median())
    cal=json.loads(Path('design/fill/schedule.json').read_bytes())['sectors']
    rows=[]
    for pad in (0.,.4,.95):
        n=np.zeros_like(p,dtype=int)
        for sect in [71,72]:
            starts=np.array([r['tjd']for r in cal[str(sect)]['times']]).reshape(-1,2)+2167.
            for l,u in starts:
                c=t+np.rint((.5*(l+u)-t)/p)*p
                n+=(c>l+pad+.5*d)&(c<u-pad-.5*d)
        for model,sd in [('best',1050.),('previous',noise),('attenuated',noise/np.sqrt(.70)),('high',2400.)]:
            # Upper proxy for an isolated signal under independent Gaussian errors.
            z=a.in_aperture_ppm.values*np.sqrt(24.*d*n)/sd
            good=a.optimistic.values&(a.radius_re.values<=2.5)
            for subset,mask in [('all',np.ones_like(n,dtype=bool)),('small_HZ',good)]:
                rows.append(dict(pad=pad,regime=model,sigma_hour=sd,subset=subset,count=mask.sum(),
                     any=np.mean(n[mask]>=1),two=np.mean(n[mask]>=2),z_ge3=np.mean(z[mask]>=3.),
                     z_ge4=np.mean(z[mask]>=4.),z_ge5=np.mean(z[mask]>=5.),median_z_seen=np.median(z[(n>0)&mask])))
    q=pd.DataFrame(rows)
    emit(HERE/'external_power.csv',q)
    print(q[(q['pad']==.4)&(q.subset=='all')].round(4).to_string(index=False))
if __name__=='__main__':
    sys.addaudithook(offline);run()
