"""Fixed period, duration, depth and times in separate FFI sectors.

Every complete event has a free slope. Integrate over a shared grid
of correlations with independent amplitudes and scales per window.
The free depth is a signed diagnostic. Distinct reductions are never
combined as independent observations.
"""
from ffi_forecast import *
from hip_auxlikelihood import grid,basis,projector
from scipy.special import logsumexp,softmax
from glob import glob
def measures(r,h,kind,raw=False,order=1,shift=0.):
    s=int(r.sector)
    k='SAP_FLUX' if raw else ('PDCSAP_FLUX'if kind=='spoc'else ('DET_FLUX'if 'DET_FLUX'in h else 'KSPSAP_FLUX'))
    t=h['TIME'];f=h[k]
    ok=np.isfinite(t+f)&(f>0.)&(h['QUALITY']==0)
    if sum(ok)<50:return []
    t=t[ok];f=f[ok];p=r.P;d=r.D;t0=r.T+shift
    dt=np.median(np.diff(t))
    cycles=np.arange(np.ceil((min(t)-t0-.5*d)/p),np.floor((max(t)-t0+.5*d)/p)+1,dtype=int)
    out=[]
    for j in cycles:
        mid=t0+j*p
        span=min(.457*p,max(3.2*d,.16))
        off=abs(t-mid)
        z=off<span
        inside=(off<.50*d)
        if sum(z)<13 or sum(inside)<max(1.8,.40*d/dt):continue
        if min(sum(z&(t<mid-.69*d)),sum(z&(t>mid+.69*d)))<3:continue
        x=t[z];oo=abs(x-mid)>.70*d
        y=1.e6*(f[z]/np.median(f[z][oo])-1.)
        adj=(np.diff(x)<1.55*dt)&oo[1:]&oo[:-1]
        sadj=mad(np.diff(y)[adj])/np.sqrt(2.) if sum(adj)>5 else mad(np.diff(y))/np.sqrt(2.)
        if not sadj>0.:continue
        # Integrate over the exposure. Include guard against gross high outliers.
        a=trapezoid((x[:,None]-mid+dt*np.linspace(-.48,.48,25))/d).mean(axis=1)
        g=np.column_stack([y,a])
        X=basis(x,order)
        results=[]
        for amp,rho in grid():
            c,process=projector(x,X,np.full(len(x),sadj),amp,rho)
            Y,H=process(g).T
            results.append((c-.5*Y@Y,-Y@H,H@H))
        meta=dict(tic=r.tic,P=r.P,label=r.label,sector=s,cy=j,t=mid,src=kind,field='raw'if raw else 'corr',n=sum(z),
                  inside=sum(inside),white=sadj,dt=dt*1440.,ref=r.depth,phase_shift=shift)
        out.append((meta,np.array(results)))
    return out
def summary(controls,dh=None,diagnostic=False):
    m=controls[0][0];ref=m['ref']
    names=['tic','P','label','src','field','ref','phase_shift']
    row={k:m[k]for k in names};row['nevt']=len(controls);row['nsec']=len(set(c['sector']for c,u in controls))
    ll0=np.zeros(3);xs=np.array([ref,.68*ref,-ref])
    z=[];hg=[]
    for a,g in controls:
        r,b,h=g.T
        L=r-logsumexp(r)
        ll0+=logsumexp(L[:,None]+np.outer(b,xs)-.5*np.outer(h,xs*xs),axis=0)
        w=softmax(L)
        z.append(w@b);hg.append(w@h)
    row.update(gain=ll0[0],gain68=ll0[1],invert=ll0[2],z0=sum(z)/np.sqrt(sum(hg)))
    if diagnostic:
        scale=max(1.6*ref,12./np.sqrt(sum(hg)),abs(sum(z)/sum(hg))*2.2)
        for trial in range(5):
            x=np.linspace(-scale,scale,1201)
            l=0.
            for _,g in controls:
                r,b,h=g.T
                l+=logsumexp((r-logsumexp(r))[:,None]+np.outer(b,x)-.5*np.outer(h,x*x),axis=0)
            if max(l[0],l[-1])<max(l)-15.:break
            scale*=2.
        w=softmax(l);a,b,c=np.interp([.16,.50,.84],np.cumsum(w)-.5*w,x)
        row.update(depth=b,minus=b-a,plus=c-b,z=b*2./(c-a),peak=max(l))
    return row
def all_tests(tag='initial',kind='qlp'):
    x=load(tag);rows=[];tab=[];per=[]
    for (t,label),q in x.groupby(['tic','label']):
        collected=[];n=0
        for r in q.itertuples():
            sector=int(r.sector)
            dest=SV/str(t)/f'spoc_s{sector:04d}.npz'if kind=='spoc'else Path('data/sparse')/str(t)/f'qlp-s{sector:04d}.fits'
            if not dest.exists():continue
            h=load_sec(t,sector,kind);n+=1
            for raw in [False,True]:
                a=measures(r,h,kind,raw)
                collected.extend(a)
                if a:
                    per.append(dict(**summary(a,diagnostic=True),s=sector))
                    for b,v in a:
                        z=summary([(b,v)])
                        rows.append({**b,**z})
        if collected:
            for field in ['corr','raw']:
                a=[p for p in collected if p[0]['field']==field]
                if not a:continue
                z=summary(a,diagnostic=True);tab.append(z)
                print(t,label,field,n,z['nsec'],z['nevt'],*(round(z[k],2)for k in ['ref','depth','minus','plus','z','gain','gain68']),flush=True)
    for name,data in [('summary',tab),('by_sector',per),('events',rows)]:
        pd.DataFrame(data).to_csv(D/f'{tag}_{kind}_{name}.csv',index=False)
if __name__=='__main__':
    for cmd in sys.argv[1:]:
        all_tests(*cmd.split(':'))

