"""Transit tests on the frozen TESS periods and catalog controls in Kepler.
Local affine background in each usable visit. Propagate exposure integration.
No combination of correlated reductions. Report fitted depth at each clock.
"""
from kepler_targets import *
from prepare import delta,mad
from functools import lru_cache
from types import SimpleNamespace
@lru_cache(None)
def koi(t):
    return pd.read_csv('results/known.csv').query('tic==@t and status=="Planet"').copy()
def prepare(r,stream='pdc',exclude=None,inject=False):
    time=[];depth=[];e=[];dt=[];seg=[];extra=[]
    t=r['tic']
    for f in sorted((DATA/str(r['kic'])).rglob('kplr*.npz')):
        h=json.loads(f.with_suffix('.json').read_text());assert sha(f.read_bytes())==h['extracted_sha256']
        field='PDCSAP_FLUX'if stream=='pdc'else'SAP_FLUX'
        with np.load(f)as a:
            z=a['TIME'].astype(float)+(h['BJDREFI']-2457000+h['BJDREFF'])
            y=a[field].astype(float);err=a[field+'_ERR'].astype(float)
            use=np.isfinite(z+y+err)&(a['SAP_QUALITY']==0)&(err>0.)&(y>0)
        for q in koi(t).itertuples():
            if q.pl_name!=exclude:
                use&=abs(delta(z,q.pl_orbper,q.t0))>.90*q.pl_trandur/24.+.5*h['TIMEDEL']
        if sum(use)<30:continue
        z=z[use];y=y[use];err=err[use]
        norm=np.median(y);fac=h['CROWDSAP']if stream=='sap'else 1.
        y=(y/norm-1.)*1.e6/fac;e0=err*1.e6/(norm*fac)
        cad=h['TIMEDEL'];wn=mad(np.diff(y)[np.diff(z)<cad*1.3])/np.sqrt(2)
        e0*=np.clip(wn/np.median(e0),.88,100.)
        if inject:y-=r['ppm']*shape(delta(z,r['P'],r['E']),r['D'],cad)
        time.append(z);depth.append(y);e.append(e0);dt.append(np.full(len(y),cad));seg.append(np.full(len(y),h['QUARTER']))
        extra.append(dict(kic=r['kic'],tic=t,stream=stream,q=h['QUARTER'],cad=cad,nt=len(y),first=z.min(),last=z.max(),wn=wn,frac=fac))
    return SimpleNamespace(t=np.concatenate(time),y=np.concatenate(depth),e=np.concatenate(e),dt=np.concatenate(dt),s=np.concatenate(seg),meta=extra)
def area(x):
    # antiderivative of a unit trapezoid from the left edge.
    return np.where(x<-.57,0.,np.where(x<-.4,(x+.57)**2/.34,np.where(x<.4,x+.485,np.where(x<.57,.97-(.57-x)**2/.34,.97))))
def shape(x,d,cad):
    return (area((x+.5*cad)/d)-area((x-.5*cad)/d))*d/cad
def measure(a,p,e,d,rate,full=False):
    cy=np.rint((a.t-e)/p).astype(int)
    x=a.t-e-cy*p
    ok=abs(x)<min(p*.44,max(2.9*d,.29))
    c=cy[ok];x=x[ok];dt=a.dt[ok];y=a.y[ok];s=a.s[ok]
    if not len(c):return {},None
    g=shape(x,d,dt)
    ix=c-c.min();w=a.e[ok]**-2
    def cnt(q):return np.bincount(ix,weights=q)
    left=cnt(x<-.72*d);right=cnt(x>.72*d);nin=cnt(g>.02)
    A=cnt(w);B=cnt(w*x);C=cnt(w*x*x);H=cnt(w*g);G=cnt(w*g*x);K=cnt(w*y);L=cnt(w*y*x)
    den=A*C-B*B
    use=(left>=3)&(right>=3)&(cnt(g*dt)>.38*d)&(den>0.)&(nin>1)
    den=np.where(use,den,1.)
    v=cnt(w*g*g)-(C*H**2-2.*B*H*G+A*G**2)/den
    u=-cnt(w*g*y)+(C*H*K-B*(H*L+G*K)+A*G*L)/den
    j=np.flatnonzero(use&(v>1.e-15))
    if not len(j):return {},None
    u=u[j];v=v[j]
    # Per-event Student-t robust location with empirical floor on scatter.
    q=u/np.sqrt(v)
    b0=np.median(u/v)
    f=max(1.,mad(q-b0*np.sqrt(v)))if len(j)>=6 else 1.
    b=b0
    for _ in range(8):
        wt=5./(5.+((u-b*v)/np.sqrt(v)/f)**2)
        b=(wt@u)/(wt@v)
    se=f/np.sqrt(wt@v)*1.09
    obj=lambda m:-3.*np.log1p(((u-m*v)/np.sqrt(v)/f)**2/5.).sum()
    out=dict(n=len(j),dep=b,se=se,z=b/se,scale=f,gain=obj(rate)-obj(0.),best=obj(b)-obj(0.),z_white=u.sum()/v.sum()**.5,raw=u.sum()/v.sum(),pred_z=rate/se)
    if not full:return out,None
    evt=pd.DataFrame(dict(cy=j+c.min(),tc=e+(j+c.min())*p,left=left[j],right=right[j],num=nin[j],dep=u/v,err=v**-.5,z=q,wrobust=wt))
    return out,evt
def run():
    data=[];ev=[];tr=[];meta=[]
    for r in check():
        t=r['tic'];k=r['kic']
        bodies=[(q.pl_name,q.pl_orbper,q.t0,q.pl_trandur/24.,q.depth)for q in koi(t).itertuples()]
        for source in ['pdc','sap']:
            for name,p,e,d,rate in bodies+[('trial',r['P'],r['center'],r['D'],r['ppm'])]:
                a=prepare(r,source,exclude=name)
                m,evt=measure(a,p,e,d,rate,True)
                row=dict(tic=t,kic=k,stream=source,label=name,p=p,e=e,d=d,rate=rate)
                if evt is not None:ev.append(evt.assign(**row))
                rec={**row,**m}
                if name=='trial':
                    meta.extend(a.meta)
                    ai=prepare(r,source,inject=True)
                    q,_=measure(ai,p,e,d,rate)
                    rec['recovery']=q.get('dep',np.nan)-m.get('dep',np.nan)
                    # Anchor at center of TESS span, and permit 0.5 duration
                    # variation of the epoch there. Every period retained.
                    tests=[]
                    for ds in np.linspace(-1.,1.,129):
                        for er in np.linspace(-.5,.5,9):
                            shift=e+er*d;pp=p+r['dp']*ds
                            x,_=measure(a,pp,shift,d,rate)
                            tests.append(dict(tic=t,stream=source,p=pp,e=shift,dp=ds,de=er,**x))
                    tr.extend(tests)
                    u=pd.DataFrame(tests);z=u.loc[u.gain.idxmax()]
                    rec.update(maxz=u.z.max(),max_gain=u.gain.max(),maxerr=u.se.max(),best_dp=z.dp,best_de=z.de,ntests=u.n.notna().sum())
                data.append(rec);print(t,source,name,*[round(rec.get(z,np.nan),2)for z in ['n','dep','se','z','gain','maxz','max_gain','recovery']],flush=True)
    for name,z in [('measure',pd.DataFrame(data)),('trials',pd.DataFrame(tr)),('events',pd.concat(ev,ignore_index=True)),('sectors',pd.DataFrame(meta))]:
        z.to_csv(D/f'{name}.csv',index=False)
if __name__=='__main__':run()
