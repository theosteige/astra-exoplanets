"""Search CHEOPS discovery-only files against signed event templates, with known-planet controls."""
import json,math,argparse,sys
from pathlib import Path
from collections import Counter
from ch_fetch import roster,C,now,put,paths
from ch_series import raw,read_visit,bin_visit,star
from ch_fit import search,controls,domain
from ch_inventory import write
import numpy as np
def out(key,ap):return C/'scans'/ap/(key+'.json')
def analyze(k,ap):
    v=roster()[1][k];t=int(v['tic']);q=star(t)
    x=raw(read_visit(k,ap));b=bin_visit(x,t)
    peaks=search(b,t,threshold=2.5)
    positive=controls(x,t)
    for r in peaks:
        lo,hi=domain(q,r['hours']/24.);r.update(pl=lo,ph=hi,rp=float(109.08*q.rad*np.sqrt(r['depth']*1.e-6)))
    rep=dict(tic=t,key=k,aperture=ap,n=len(x.t)if x else 0,bins=len(b.t)if b else 0,hours=float(sum(b.N)*b.cad*24)if b else 0.,peaks=peaks,controls=positive)
    for r in peaks+positive:
        r['tic']=t;r['file_key']=k;r['aperture']=ap
    return rep
def encoded(r):return (json.dumps(r,sort_keys=True,allow_nan=False,indent=1)+'\n').encode()
def run(ap,only=(),resume=False):
    keys=[k for k,v in roster()[1].items()if not only or int(v['tic'])in only]
    stats=[];peaks=[];known=[]
    for i,k in enumerate(keys):
        p=out(k,ap)
        if resume and p.is_file():rep=json.loads(p.read_bytes())
        else:rep=analyze(k,ap);put(p,encoded(rep))
        peaks.extend(rep.pop('peaks'));known.extend(rep.pop('controls'));stats.append(rep)
        if (i+1)%100==0 or i+1==len(keys):print(now(),ap,i+1,len(peaks),len(known),flush=True)
    if only:return
    write('stats_'+ap+'.csv',stats);write('peaks_'+ap+'.csv',peaks);write('positive_'+ap+'.csv',known)
    print(dict(eligible=sum(r['bins']>0 for r in stats),hours=sum(r['hours']for r in stats),signed_counts=dict(Counter(r['sign']for r in peaks)),known_ge3=sum(r['z']*r['sign']>=3. for r in known)),flush=True)
if __name__=='__main__':
    if (C/'prospective/freeze.json').is_file():raise RuntimeError('frozen')
    p=argparse.ArgumentParser();p.add_argument('ap',choices=['default','rinf']);p.add_argument('--tic',nargs='*',type=int);p.add_argument('--resume',action='store_true');a=p.parse_args();run(a.ap,a.tic,a.resume)
