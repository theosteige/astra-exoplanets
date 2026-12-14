"""Diagnostic only. At a failed discovery phase, track RV sign, alias leakage and sensitivity."""
from gd_extract import *
P=67.10521007911575
EPOCH=2458782.394341158
YEAR=365.25
def model(g,inst,variant):
    t=g.bjd.to_numpy();rv=g.rv.to_numpy();e=g.err.to_numpy()
    tau=t-EPOCH
    offset=np.unique(g.inst)
    def waves(period):
        phase=2*np.pi*tau/period
        return [-np.sin(phase),np.cos(phase)]
    X=[(g.inst.to_numpy()==u).astype(float)for u in offset]
    X.append((t-t.mean())/np.ptp(t))
    known=len(X)
    X.extend(waves(38.140 if variant=='early'else 38.142));X.extend(waves(727.562))
    block=None
    if variant in ('rotation','photometric','exact_alias','b_harmonic','early'):
        block={'rotation':56.5,'photometric':61.8,'exact_alias':1/(1/P+1/YEAR),'b_harmonic':38.142/2,'early':38.140/2}[variant]
        X.extend(waves(block))
    if variant=='telemetry':
        keys={'Keck':['sval'],'CARMENES':['dlw','halpha','ccf_bis','berv'],'SPIRou':['berv','ccf_fwhm','ccf_bis','tlpeh2o']}[inst]
        for k in keys:
            v=g[k].to_numpy();good=np.isfinite(v)
            if sum(good)>=.8*len(v)and np.nanstd(v)>0:X.append(np.clip(np.nan_to_num((v-np.nanmedian(v))/np.nanstd(v)),-4,4))
    base=np.column_stack(X);assert np.linalg.matrix_rank(base)==base.shape[1]
    residual=rv-base@np.linalg.lstsq(base,rv,rcond=1e-9)[0]
    scatter=1.4826*np.median(abs(residual-np.median(residual)))
    jitter=np.sqrt(max(.3**2,scatter**2-np.median(e)**2));sigma=np.hypot(e,jitter)
    def regression(design):
        x=design/sigma[:,None];y=rv/sigma;rank=np.linalg.matrix_rank(x)
        if rank!=x.shape[1]:raise ValueError('rank')
        inv=np.linalg.pinv(x,rcond=1e-9)
        b=inv@y;d=y-x@b
        white=np.linalg.norm(inv,axis=1)*max(1.,np.linalg.norm(d)/np.sqrt(len(d)-rank))
        h=np.sum(x*inv.T,axis=1);psi=(d/(1.-h))*inv
        se=[white,np.linalg.norm(psi,axis=1)]
        for offset in (0.,7.,14.,21.):
            cells=np.floor((t+offset)/28.)
            sums=np.column_stack([np.sum(psi[:,cells==c],axis=1)for c in np.unique(cells)])
            se.append(np.linalg.norm(sums,axis=1))
        return b,np.max(se,axis=0),white
    b0,s0,_=regression(base)
    Kb=np.linalg.norm(b0[known:known+2]);eb=np.max(s0[known:known+2])
    syn,quad=waves(P);b,se,w=regression(np.column_stack([base,syn]))
    qa,qe,_=regression(np.column_stack([base,quad]))
    block_window=abs(np.mean(np.exp(2j*np.pi*t/YEAR)))
    A=np.column_stack(waves(56.5));u=np.eye(len(t))-base@np.linalg.pinv(base)
    r=u@syn;M=u@A
    aliasproj=np.linalg.norm(M@np.linalg.lstsq(M,r,rcond=1e-8)[0])/np.linalg.norm(r)
    return dict(instrument=inst,variant=variant,n=len(rv),span=np.ptp(t),jitter=jitter,Kb=Kb,Kb_error_scale=eb,
            effective_K=b[-1],formal=w[-1],stress=se[-1],z=b[-1]/se[-1],mirror=-b[-1]/se[-1],quad=qa[-1]/qe[-1],
            annual_window=block_window,alias_leakage=aliasproj if variant!='rotation'else np.nan)
def score():
    receipt_doc=json.loads((OUT/'extract.json').read_bytes())
    if receipt_doc['nightly']!=digest(OUT/'nightly.csv.gz'):raise ValueError('nightly')
    if digest(__file__)!=json.loads((OUT/'scope.json').read_bytes())['scripts']['gd_score.py']:raise ValueError('code')
    g=pd.read_csv(OUT/'nightly.csv.gz')
    out=[]
    for name,d in g.groupby(g.inst.str.split('_').str[0]):
        for v in ['base','early','b_harmonic','rotation','exact_alias','photometric','telemetry']:
            out.append(model(d,name,v))
        for i,h in enumerate(np.array_split(np.arange(len(d)),2)):
            z=model(d.iloc[h],name,'base');z['variant']='half_'+str(i+1);out.append(z)
    a=pd.DataFrame(out)
    ref=OUT/'velocities.csv';csv=a.to_csv(index=False,float_format='%.9g')
    if ref.exists()and ref.read_text()!=csv:raise ValueError('csv changed')
    if not ref.exists():ref.write_text(csv)
    print(a[a.variant.isin(['base','rotation','telemetry'])][['instrument','variant','n','Kb','effective_K','stress','z','quad','alias_leakage']].round(3).to_string(index=False))
if __name__=='__main__':score()
