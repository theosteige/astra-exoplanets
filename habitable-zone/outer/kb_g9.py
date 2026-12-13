"""Discovery-only test of a two-event hypothesis. Uses K2 C16 data, including overlap with b."""
from kb_series import K,load,star,Row,original,roster,read_k2,k2_paths
from kb_inventory import write
from common import phase,mad
import triage, json, math
import numpy as np
EP=212048748
def line(t,y,mid,d,inner=False):
    x=(t-mid)/d
    out=(abs(x)>=.63)&(abs(x)<1.85)
    if min(sum(out&(x<0)),sum(out&(x>0)))<2:return
    # Fixed local affine interpolation and two-sided robust out-of-transit uncertainty.
    poly=np.polyfit(x[out],y[out],1)
    res=y-np.polyval(poly,x)
    use=abs(x)<.43
    return res,out,use,max(1.,mad(res[out])),poly
def events(z,mid,d,kind):
    t,y,dt,wn=z
    fit=line(t,y,mid,d)
    if fit is None:return
    res,out,use,s,poly=fit
    a=(abs(t-mid)<d)
    print(kind,'T',round(mid,6),'n',use.sum(),'depth',round(-np.mean(res[use]),1),'sig',round(s,1),'ppm',[(round((u-mid)*24.,2),round(w))for u,w in zip(t[a],res[a])],flush=True)
def matched(z,mid,d,kind,p,t0):
    t,y,dt,wn=z
    target=round((mid-t0)/p);b=t0+target*p
    # Match data to a reference made by stacking all other b transits.
    v=line(t,y,mid,d)
    if v is None:return
    res,out,use,s,poly=v
    x=t[use]-b
    companions=[]
    for n in range(-300,300):
        if n==target:continue
        u=t0+n*p
        if not t[0]+2*d<u<t[-1]-2*d:continue
        w=line(t,y,u,d)
        if w is None:continue
        delta=t-u; idx=abs(delta)<d*.85
        if sum(idx)<6 or np.diff(t[idx]).max()>dt*2.7:continue
        companions.append((n,np.interp(x,delta[idx],w[0][idx])))
    cp=np.array([a[1]for a in companions]);dep=-np.mean(res[use])
    print(kind,'b covered',len(cp),'b-phase-offset',round((mid-b)*24,2),'depth overlap',round(dep,1),'other median',round(-np.median(cp.mean(axis=1)),1),'scatter',round(mad(cp.mean(axis=1)),2),'excess',round(dep+np.median(cp.mean(axis=1)),1),flush=True)
    print('minutes',np.round(x*1440.).tolist(),'overlap',np.round(res[use]).tolist(),'comparison',np.round(np.median(cp,axis=0)).tolist(),flush=True)
    return dict(kind=kind,epoch=mid+2457000.,n=int(len(cp)),depth=dep,sigma=float(mad(cp.mean(axis=1))),excess=float(dep+np.median(cp.mean(axis=1))),reference_depths=(-cp.mean(axis=1)).tolist())
def main():
    r=next(v for v in json.loads((K/'discovery'/f'{EP}.json').read_bytes())['screen']if v['sign']>0)
    h=star(EP);o=next(x for x in original()[EP]if x.default);p=o.p;b=o.e;t0=r['epoch'];d=r['hours']/24.;trial=r['p']
    report=[]
    seq=load(EP,p,onlyk=True)
    for kind,S in [('sff',seq[0]),('pdc',seq[1])]:
        z=S[216];events(z,t0,d,kind);events(z,t0+trial,d,kind)
        report.append(matched(z,t0+trial,d,kind,p,b))
    m,path=k2_paths(EP,16,'pdc')
    with np.load(path)as b:
        t=b['TIME']-2167.
        for mid in (t0,t0+trial):
            q=abs(t-mid)<.095
            print('PDC',round(mid,5),'quality',b['SAP_QUALITY'][q].tolist(),flush=True)
            for key in ('SAP_FLUX','POS_CORR1','POS_CORR2','MOM_CENTR1','MOM_CENTR2'):
                y=b[key].astype('d');ok=np.isfinite(t+y)
                if key=='SAP_FLUX':y=1.e6*(y/np.nanmedian(y)-1.)
                else:y*=1000
                v=line(t[ok],y[ok],mid,d)
                if v is None:continue
                resid,out,use,s,poly=v
                print(key,round(np.mean(resid[use]),3),round(s,3),np.round(resid[abs(t[ok]-mid)<.086],2).tolist())
    (K/'g9_overlap.json').write_text(json.dumps(report,indent=2)+'\n')
    controls=[]
    for (ep,c),z in roster()[1].items():
        if c!=16:continue
        try:sff,pdc,_,_,_=load(ep,onlyk=True)
        except FileNotFoundError:continue
        for key,seq in [('pdc',pdc),('sff',sff)]:
            if 216 not in seq:continue
            v=triage.window(seq[216],t0,d)
            if v is None:continue
            C,cover,side,wn,cad=v;grid=np.linspace(-3000,3000,301);ll=triage.delta(C,grid)
            j=np.argmax(ll)
            controls.append(dict(epic=ep,kind=key,channel=json.loads(k2_paths(ep,c,'pdc')[0].read_bytes()).get('channel'),depth=grid[j],z=np.sign(grid[j])*np.sqrt(2*max(0.,ll[j])),cover=cover,wing=side))
    if controls:write('g9_controls.csv',controls)
if __name__=='__main__':main()
