"""Signed candidate list, previously spent real control, and sensitivity at preselected phases."""
from ll_scan import *

def fixed(vs,p,t,h,sign):
    return score(vs,dict(period=p,epoch=t,duration=h,sign=sign))

def injections(vs):
    a=[]
    for p,phi in [(7.921,.32),(9.76341,.17),(11.29,.66),(13.571,.20),(17.715,.79),(21.013,.35)]:
        t=vs[0]['t'][0]+phi*p;h=.8*1.8149*STAR[0]*(p/STAR[1])**(1/3.)/24.
        for r in [1.,1.6,2.5]:
            d=(r/109.076/STAR[0])**2
            for sign in (1,-1):
                trial=[]
                for v in vs:
                    vec=sign*d*trap(((v['t']-t+.5*p)%p-.5*p)/h)
                    trial.append(dict(v,pdc=v['pdc']-vec,sap=v['sap']-vec))
                w,_=fixed(trial,p,t,h,sign)
                cut=clean(w,1)
                a.append(dict(inj_radius=r,inj_ppm=d*1e6,pass_signal=not cut,fail=','.join(cut),**w))
    return a

def run(code,folder,dest):
    if dest.exists():raise FileExistsError(str(dest))
    dest.mkdir(parents=True)
    C=[];D=[];obs=[]
    for x,a,r in load(code,folder):
        v=prep(bin4(x,a));(C if x['role']=='control' else D).append(v)
        obs.append(dict(tic=x['tic'],sector=x['sector'],role=x['role'],tmin=v['t'][0],tmax=v['t'][-1],
                bins=len(v['t']),mad_ppm=v['scatter']*1e6,white_ppm=v['floor']['pdc']*1e6,hash=r['sha256']))
    if len(C)!=8 or len(D)!=2:raise ValueError('missing')
    ctl=json.loads((L/'control.json').read_bytes())
    control,control_events=fixed(C,num(ctl['period']),num(ctl['t0_btjd']),num(ctl['window_h'])/24.,1)
    ready=bool(control['n']>=6 and control['z']>=5 and control['sap_z']>=3)
    print('TOI-6002 b published clock:',control['n'],control['z'],control['sap_z'],ready,flush=True)
    write(dest/'observations.csv',obs)
    jwrite(dest/'control.json',dict(positive=control,negative_at_clock=-control['z'],events=control_events,pass_calibration=ready))
    pair=[v for v in C if v['sector']in (54,55)]
    blind,_,volume=screen(pair)
    p0,t0,span0=num(ctl['period']),num(ctl['t0_btjd']),num(ctl['window_h'])/24.
    def agrees(r):
        rel=(r['period']-p0)/p0
        anchor=t0+round((pair[0]['t'][0]-t0)/p0)*p0
        diff=(r['epoch']-anchor+.5*r['period'])%r['period']-.5*r['period']
        return bool(abs(rel)<.01 and max(abs(diff),abs(diff+rel*(pair[-1]['t'][-1]-anchor)))<=span0)
    for r in blind:r['at_known_clock']=agrees(r)
    write(dest/'control_pair.csv',blind)
    a,b,g=screen(D);inj=injections(D)
    for r in a:r['promoted']=bool(ready and r['bls_eligible'])
    write(dest/'peaks.csv',a);jwrite(dest/'events.json',b);write(dest/'injections.csv',inj)
    def best(s):
        r=max([t for t in a if t['sign']==s],key=lambda x:x['z'])
        return {k:r[k]for k in ('rank','period','epoch','n','z','drop','sap_z','radius','reasons','promoted')}
    result=dict(allocation=code,role='discovery only, no holdouts',positive=ready,z=control['z'],control_sap=control['sap_z'],grid=g,
             pair_grid=volume,pair_match=[r['rank']for r in blind if r['at_known_clock']and r['sign']==1],
             best_dip=best(1),best_bright=best(-1),promoted=[r['rank']for r in a if r['promoted']],
             recovered=[dict(radius=r,sign=sg,n=sum(q['pass_signal']for q in inj if q['inj_radius']==r and q['sign']==sg),of=6)for r in (1.,1.6,2.5)for sg in (1,-1)])
    jwrite(dest/'summary.json',result)
    print(json.dumps(result),flush=True)
    return result
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('supply the allocation digest')
    run(sys.argv[1],L/'D',L/'screen')
