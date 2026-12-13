"""Secondary, post-hoc FFI quality checks. No clipping on summed photometry."""
import hip37171_measure as m
from hip37171_measure import *
from scipy.ndimage import median_filter,binary_dilation
D=HOME/'motion';D.mkdir(exist_ok=True)
def bad(s,cut=.06,pad=2):
    z=base(s);iy,ix=np.indices(z.r.shape);ok=(z.q==0)
    f=(z.f-z.sky[:,None,None])*(z.r<3.7)
    total=f.sum(axis=(1,2))
    x=(f*ix).sum(axis=(1,2))/total;y=(f*iy).sum(axis=(1,2))/total
    w=(f*(z.r**2)).sum(axis=(1,2))/total;peak=f.max(axis=(1,2))/total
    def center(a):
        u=np.arange(len(a));i=np.flatnonzero(ok&np.isfinite(a))
        return a-median_filter(np.interp(u,i,a[i]),size=131,mode='nearest')
    shift=np.hypot(center(x),center(y));width=center(w);sharp=center(peak)
    mask=ok&((shift>cut)|(abs(sharp)>.6*cut)|(abs(width)>2*cut))
    q=mask.copy()
    if pad:q=binary_dilation(mask,iterations=pad)
    data=pd.DataFrame(dict(t=z.t,q=z.q,x=x,y=y,shift=shift,peak=peak,sharp=sharp,moment=w,width=width,mask=mask,remove=q))
    return q,data
@lru_cache(24)
def info(s,cut,pad):return bad(s,cut,pad)
def alt(s,radius=2.5,sky=True,clock='target',allow=False,cut=.06,pad=2):
    v=curve(s,radius,sky,clock,allow)
    v.ok&=~info(s,cut,pad)[0];return v
def run():
    m.F=D
    # m.seal reads the original lock, not the output directory.
    check=m.seal
    def original():
        m.F=F
        try:return check()
        finally:m.F=D
    m.seal=original
    m.curve=alt
    for s in [110,109,108]:
        _,d=info(s,.06,2)
        d.to_parquet(D/f'diagnostics_{s}.parquet')
        print('excised',s,d['mask'].sum(),((d.q==0)&d.remove).sum(),flush=True)
        m.test(s)
def extra():
    obj=body(0);rec=[]
    for s in [110,109,108]:
        for cut,pad in [(.03,1),(.06,0),(.06,2),(.06,4),(.10,2),(.12,1)]:
            v=alt(s,cut=cut,pad=pad)
            L=[]
            for c in CY[s]:
                w=vis(v,T,obj.epoch+obj.period*c,obj.days,c,fac=0.,binwin=1)
                if not w:continue
                w.g=template(obj,w.x,w.dt)
                u=fixed(w.x,w.y,w.X,w.err,w.g,ref=obj.depth)
                L.append(getcurve(w))
                rec.append(dict(s=s,cut=cut,pad=pad,cy=c,ne=w.n,inside=w.inside,**u))
            if L:rec.append(dict(s=s,cut=cut,pad=pad,cy=-1,**joint(L,obj.depth)))
    z=pd.DataFrame(rec);z.to_csv(D/'cuts.csv',index=False)
    print(z.query('s==110 & cy<0')[['cut','pad','joint_dep','joint_se','z','atref']].round(3).to_string(index=False))
if __name__=='__main__':
    for k in sys.argv[1:]:dict(test=run,extra=extra)[k]()
