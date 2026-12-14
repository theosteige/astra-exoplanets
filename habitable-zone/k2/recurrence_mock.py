"""Offline parser and end-to-end test on approved C6 exposures with a known injection."""
import io
import numpy as np
import pandas as pd
from astropy.io import fits
from recurrence_prior import EPIC,DEST,read,discovery,inputs,shape,CYCLES
from recurrence_test import evaluate,parse,prefix,pack,pin,compare


def development():
    discovery()
    # The exercise deliberately reuses a successful developmental implant.
    # This tests data handling, not out-of-sample performance.
    v=pd.read_csv(DEST/'injections.csv')
    r=v[(v.alias=='short')&(v.sign==1)&(v.scale==1)&(v.outcome=='recover')].iloc[0]
    a,p,d,g,b=read('short')[r.draw]
    _,fc,ss,_=inputs(EPIC,6)
    def add(t,y):
        return y-sum(b*shape(t-a-p*n-r.anchor,d,g)for n in CYCLES['short'])
    _,t,y,s,gap,flags=fc[0]
    cols=[fits.Column(name=name,array=arr,format=fmt)for name,arr,fmt in [
        ('TIME',t,'D'),('FCOR',1.+1.e-6*add(t,y),'D'),('QUALITY',flags,'J')]]
    demo=fits.BinTableHDU.from_columns(cols,name='ARRAYS')
    fp=io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(),demo]).writeto(fp)
    test=parse('FCOR',prefix(fp.getvalue()))
    _,u,y,_=ss[0]
    text='BJD - 2454833, Corrected Flux\n'+''.join(f'{x:.13f}, {z:.14f},\n'for x,z in zip(u,1.+1.e-6*add(u,y)))
    test.update(parse('SFF',text.encode()))
    result=evaluate(test,anchor=r.anchor)
    print('C6 APPROVED IMPLANT',int(r.draw),r.anchor,result['outcome'],result['gates'],flush=True)
    print('Strict',result['clean_mask'],flush=True)
    if result['outcome']!='recover':raise RuntimeError('Full replay failed to recover development injection')
    q=dict(simulated=True,campaign=6,epic=EPIC,implant_index=int(r.draw),
           anchor=r.anchor,prior_selection='First successful ordinary development injection',**result)
    dest=DEST/'synthetic.json'
    if dest.exists():
        import json
        compare(q,json.loads(dest.read_bytes()))
    else:pin(dest,pack(q))


if __name__=='__main__':development()
