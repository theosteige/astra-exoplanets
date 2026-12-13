"""Replay a discovery prediction on FFI discovery extensions, averaging over timing error.

The predictions are conditional on the chosen local period island. This is a
diagnostic method check, developed after the discovery extensions were seen.
The two extractions share exposures. Never count them as independent data.
"""
import numpy as np
import pandas as pd
import json,sys
from local_clock import blocks,loglike,logsumexp,mad,REPORT,sha
from hybrid_ffi import load,check_inputs
def logmean(x):
    return float(logsumexp(x)-np.log(len(x)))
def test(rdir,tic,d):
    draws=rdir/str(tic)/'draws.csv'
    samples=pd.read_csv(draws).to_numpy()
    b,p,dh,ing,dep=np.median(samples,axis=0)
    tau=dh/24
    rec=json.loads((rdir/'extension_inputs.json').read_text())
    visit=next(z for z in rec if z['tic']==tic)
    hashes={int(m['SECTOR']):m['sha256']for m in visit['records']}
    data=list(load(tic))
    assert set(hashes).issubset(d[tic]) and {m['SECTOR']:m['sha256']for m,*_ in data}==hashes
    result=[]
    for idx,ch in [(2,'primary'),(3,'alternate')]:
        U=np.zeros(len(samples));events=[]
        for a in data:
            m,t,*_=a;arr=a[idx].astype('d');exp=a[4].astype('d')/86400
            if len(t)<16:continue
            cad=float(np.median(exp))
            assert np.isfinite(cad) and cad>0
            for j in range(int(np.ceil((t.min()-b-.5*tau)/p)),int(np.floor((t.max()-b+.5*tau)/p))+1):
                center=b+j*p
                local=abs(t-center)<3.22*tau;f=arr[local];tt=t[local]
                if len(f)<10:continue
                stable=(abs(tt-center)>.74*tau)
                ok=stable[:-1]&stable[1:]&(np.diff(tt)<1.4*cad)
                diff=np.diff(f)
                sigma=max(abs(np.median(f))*1.e-5,mad(diff[ok]if sum(ok)>=6 else diff)*.7071)
                v=blocks(tt,f,np.full_like(f,sigma),exp[local]/cad,center,tau,cad)
                if not v:continue
                v.update(cycle=j,tc=center)
                marginal=loglike(samples,v)
                U+=marginal
                events.append(dict(sector=int(m['SECTOR']),cycle=j,center=center,cadence_s=cad*86400.,coverage=v['coverage'],marginal_log_ratio=logmean(marginal),timing_90_min=np.quantile((samples[:,0]+samples[:,1]*j-center)*1440,[.05,.95]).tolist()))
        if events:result.append(dict(tic=tic,channel=ch,draw_sha256=sha(draws),source=hashes,events=events,log_ratio=logmean(U),median_depth=dep))
    return result
if __name__=='__main__':
    folder=REPORT/sys.argv[1];_,d=check_inputs();rows=[]
    for tic in map(int,sys.argv[2:]):
        rows.extend(test(folder,tic,d))
    for x in rows:print(x['tic'],x['channel'],len(x['events']),round(x['log_ratio'],3))
    (folder/'diagnostic_replay.json').write_text(json.dumps(rows,indent=2)+'\n')
