"""Sign-invariant discovery-side stress tests of every shortlisted TESS signal."""
import math,json
from collections import Counter,defaultdict
import numpy as np
from ch_clocks import C,Row,star,triage,tess_curve,write,read
from ch_series import refs
from common import phase,mad
from kb_stress import local
def narrow(seq,g):
    """Guard against apparent dips bracketing a large flare, or brightenings bracketing a gap.
    Excise both signs of impulse in the sidebands without discarding the central samples.
    """
    out={};rows=[]
    for sec,a in seq.items():
        t,y,cad,wn=a;ok=np.ones(len(t),bool);d=g['hours']/24.
        for v in json.loads(g['details']):
            if v['sec']!=sec:continue
            m=v['btjd'];width=(t-m)/d;q=np.abs(width)<2.05;z=(y-np.median(y[q]))/wn
            outer=q&(abs(width)>.52)
            # Joint signed impulsive veto. Empty wings already produce an unusable fit.
            bad=outer&(abs(z)>7.)
            for i in np.where(bad)[0]:ok&=(abs(t-t[i])>.24*d)|(abs(width)<.52)
            a1,sd,gap=local(a,m,d);a2,_,_=local(a,m,d,degree=2);a3,_,_=local(a,m,d,degree=3,extent=3.5);a4,_,_=local(a,m,d,extent=1.35)
            rows.append(dict(sector=sec,mid=m,p=g['p'],z=v['z1'],sign=int(g['sign']),cover=v['cover'],wing=v['wing'],linear=a1,linear_err=sd,quadratic=a2,cubic=a3,narrow=a4,gap_hours=gap,side_min=float(np.min(z[outer],initial=0.)),side_max=float(np.max(z[outer],initial=0.)),n_pulse=int(bad.sum())))
        out[sec]=(t[ok],y[ok],cad,wn)
    return out,rows
def variability(seq,g,wave=.330856):
    out={};rows=[]
    for sec,(x,y,cad,w) in seq.items():
        keep=(abs(phase(x,g['p'],g['epoch']))>1.5*g['hours']/24.)&(abs(y)<5*w)
        u=(2.*np.pi/wave)*(x-x[0])
        design=np.column_stack([np.ones(len(x)),x-x[0]]+[fn(j*u)for j in range(1,9)for fn in (np.sin,np.cos)])
        par=np.linalg.lstsq(design[keep],y[keep],rcond=None)[0]
        out[sec]=(x,y-design@par,cad,w)
        rows.append(dict(tic=g['tic'],sector=sec,short_period=wave,protected_hours=1.5*g['hours'],kept=int(keep.sum()),amp1=np.hypot(*par[2:4]),amp2=np.hypot(*par[4:6]),amp3=np.hypot(*par[6:8]),amp4=np.hypot(*par[8:10])))
    return out,rows
def run():
    shortlist=[];events=[];wave=[]
    for mode in ('dense','guided'):
        for p in sorted((C/mode).glob('*.json')):
            rep=json.loads(p.read_bytes());t=rep['tic']
            if not any(r['screen']for r in rep['rows']):continue
            seq=tess_curve(t)
            for i,r in enumerate(rep['rows']):
                if not r['screen']:continue
                clean,v=narrow(seq,r)
                if t==68581262 and abs(r['p']-20.35698)<.001:
                    clean,a=variability(clean,r);wave.extend(a)
                g=triage.assess(clean,Row(**r))
                for x in v:x.update(mode=mode,index=i,tic=t)
                events.extend(v)
                spikes=sum(x['n_pulse']>0 for x in v)
                gaps=sum(x['wing']<.15 or x['cover']<.52 or x['gap_hours']>.35*r['hours']for x in v)
                q=dict(mode=mode,index=i,tic=t,host=r['host'],p=r['p'],epoch=r['epoch'],sign=r['sign'],n=r['nvis'],depth=r['depthgp'],hours=r['hours'],rp=r['rp'],zc=r['zc'],leave=r['leave'],sap_z=r['sap_z'],ntest=r['ntest'],spikes=spikes,gaps=gaps,stress_z=g.get('zc',0.),stress_d=g.get('depthgp',0.),stress_leave=g.get('leave',0.),stress_fixed=g.get('dln_fixed',0.),known=r['known'])
                shortlist.append(q)
    write('stress_events.csv',events);write('stress.csv',shortlist);write('gj251.csv',wave)
    print(Counter((x['mode'],x['sign'],x['ntest']>0) for x in shortlist))
    for x in shortlist:
        if x['sign']==1 and x['ntest']>0:print(x['host'],round(x['p'],4),x['spikes'],x['gaps'],round(x['zc'],2),round(x['stress_z'],2),round(x['stress_leave'],2))
if __name__=='__main__':run()
