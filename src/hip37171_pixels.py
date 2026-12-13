"""Difference images in the target and the newly released FFI visits.
The FFI data have no independent spacecraft motion columns. Plane and
intercept are removed in detector space. A secondary check uses the
motion-excision mask declared after the FFI measurements.
"""
from hip37171_recheck import *
from multi_same import data,visit,prep,stat,fitpos,at
from multi_spatial import cat_offsets
from tic425_poscal import design,fit,cov_choice
from scipy.stats import chi2
import focus_scene as ps
from dataclasses import dataclass
DIF=HOME/'location';DIF.mkdir(exist_ok=True)
@lru_cache(12)
def ref_frame(s):
    h=body(0);k='ffi'if s>=110 else 'tp'
    a=data(T,s,k,False)
    if k=='ffi':
        z=base(s);a.t=z.t.copy();a.ok=a.ok&~info(s,.06,2)[0]
    if s==61:
        d=ps.raw(T,s,k)
        a.ok=((d['QUALITY']&~32768)==0)&np.isfinite(a.t+a.sky)
        a.pos=np.zeros((len(a.t),0))
    good=a.ok&np.isfinite(a.pos).all(axis=1)
    bg=good&(abs(delta(a.t,h.period,h.epoch))>.86*h.days)
    img=np.nanmedian(a.f[bg].astype(float),axis=0)
    r=ps.fitref(T,s,k,img.reshape(a.shape))
    r.empirical=(r.med-(r.model-r.star*r.f))/r.f
    print('frame',s,len(a.t),good.sum(),bg.sum(),round(r.f),round(np.nanmax(img)),flush=True)
    return a,r,good
def create(mode='motion'):
    frames={};m=body(0)
    for s in [7,34,61,88,108,109,110]:
        q=ref_frame(s)
        for cy in CY[s]:
            z=visit(T,s,0,cy,[m],mode,trace=True,observed=q)
            if z is None:continue
            z.k='ffi'if s>=110 else 'tp'
            frames[cy]=z
    return frames
def compare(seq,cat,cal,cov):
    u=[prep(v,cov)for v in seq]
    a=fitpos(u,cal=cal)
    records=[]
    for r in cat:
        e,n=cat_offsets(u,r)
        b=stat(u,e,n,cal=cal,diff=True)
        records.append(dict(source=str(r['id']),mag=r['mag'],sep=r['r'],e0=e.mean(),n0=n.mean(),
                     delta=a['ll']-b['ll'],at=b['dep'],se=b['err'],z0=b['z']))
    return a,records
def run():
    zz=[];rr=[];ss=[]
    h=ps.catalog(T);c=h[(h.mag<17.8)&(h.r<70.)].sort_values('r')
    cat=[dict(id=r.id,r=r.r,mag=r.mag)for r in c.itertuples()]
    for mode in ['motion','plain','quad','motionsky']:
        us=create(mode)
        print('visits',mode,list(us),flush=True)
        for label,seq in [('nat',[v for cy,v in us.items()if cy<156 and cy!=81]),('S61',[v for cy,v in us.items()if cy==81]),
                ('new',[v for cy,v in us.items()if cy>=156]),('main',[v for cy,v in us.items()if cy!=81]),('all',list(us.values())),
                ('early',[v for cy,v in us.items()if cy<81]),('late',[v for cy,v in us.items()if cy>81])]+[(str(cy),[v])for cy,v in us.items()]:
            if not seq:continue
            if label.isdigit()and mode!='motion':continue
            for cov,cal in [('white','emp'),('mix','emp'),('diag','emp'),('white','lib')]:
                if label.isdigit() and cov!='white':continue
                meta=dict(mode=mode,subset=label,cov=cov,cal=cal,nvis=len(seq))
                try:
                    b,r=compare(seq,cat,cal,cov)
                    zz.append(dict(**meta,**b))
                    for t in r:rr.append(dict(**meta,**t))
                    if b['z']<4.0:continue
                    g=dict(p=seq);d=design(g,cal,cov);w=fit(d,list(g))
                    for L in (0,12,30,48,90):
                        V=cov_choice(w,L);e,n=w.pos[0]
                        d2=w.pos[0]@np.linalg.solve(V,w.pos[0])
                        sep=np.array([r[1]['e0'],r[1]['n0']])
                        b2=(sep-w.pos[0])@np.linalg.solve(V,sep-w.pos[0])
                        ss.append(dict(**meta,L=L,e=e,n=n,sx=V[0,0]**.5,sy=V[1,1]**.5,xy=V[0,1],p=chi2.sf(d2,2),comp_p=chi2.sf(b2,2)))
                except np.linalg.LinAlgError:continue
    z=pd.DataFrame(zz);r=pd.DataFrame(rr);s=pd.DataFrame(ss)
    z.to_csv(DIF/'centers.csv',index=False);r.to_csv(DIF/'neighbors.csv',index=False);s.to_csv(DIF/'robust.csv',index=False)
    show(z,r,s)
def show(z=None,r=None,s=None):
    if z is None:
        z,r,s=[pd.read_csv(DIF/(k+'.csv'))for k in ['centers','neighbors','robust']]
    cut="mode=='motion' and cal=='emp' and cov=='white'"
    print(z.query(cut)[['subset','east','north','se','sn','dep','err','z','gain']].round(2).to_string(index=False))
    print(r.query(cut+" and subset=='main'").head(6)[['source','mag','sep','e0','n0','delta','at','z0']].round(2).to_string(index=False))
    print(s.query(cut+" and L==48 and nvis>=2")[['subset','e','n','sx','sy','p','comp_p']].round(4).to_string(index=False))
if __name__=='__main__':show() if 'show' in sys.argv else run()
