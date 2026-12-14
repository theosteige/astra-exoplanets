"""Apply a frozen linear Gaussian-plus-planar-sky spatial model and a fixed transit clock."""
from diagnose import *
from cutout import C
def weights(x,y,method='gaussian',width=.78):
    ii,jj=np.indices((9,9));u=jj-x;v=ii-y
    h=np.exp(-.5*(u*u+v*v)/(width*width))
    if method=='gaussian':
        A=np.array([h,np.ones_like(h),u,v]).reshape(4,-1).T
        return np.linalg.pinv(A)[0].reshape(h.shape)
    if method=='aperture':
        r=np.hypot(u,v);return np.exp(-.5*(r/.85)**2)*(r<=2.6)
    raise ValueError(method)
def extract(data,method='gaussian',width=.78,offset=None):
    t=data['time'];x=float(data['x']);y=float(data['y']);dt=float(data['dt'])
    if offset is not None:
        a,b=np.asarray(offset)@data['matrix'];x+=a;y+=b
    fl=data['flux'];ok=(data['quality']==0)&np.isfinite(t)&np.isfinite(fl).all(axis=(1,2))
    out=dict(nraw=len(t),n=int(ok.sum()),mjd_btjd_start=float(np.nanmin(t)),mjd_btjd_end=float(np.nanmax(t)),base=None)
    if not ok.any():out['reason']='empty';return None,out
    t=t[ok];fl=fl[ok].astype('d');w=weights(x,y,method,width)
    f=np.einsum('ijk,jk->i',fl,w)
    if method=='aperture':
        ii,jj=np.indices((9,9));r=np.hypot(jj-x,ii-y)
        f-=np.median(fl[:,r>=3.6],axis=1)*w.sum()
    mu=float(np.median(f));out['base']=mu
    if not mu>0:out['reason']='nonpositive';return None,out
    if len(t)<9 or np.any(np.diff(t)<=0):out['reason']='invalid_times';return None,out
    v=1-f/mu;sig=float(white(v))
    if not np.isfinite(sig) or sig<=0:out['reason']='invalid_sigma';return None,out
    out.update(reason=None,sigma=sig,dt=dt,hourppm=sig*sqrt(dt*24)*1.e6)
    return (t,v,dt,sig),out
def fixed(raw,ep,p,d,ing=.10,sgn=1,nphase=2048):
    info,ev=measure(raw,ep,p,d,ing,sgn)
    if not len(ev):return dict(n=0,nsec=0,passed=False,reason='none',events=[])
    edge=4*d/24.
    assert p>2*edge
    trial=phases(packed(raw),np.r_[ep,ep+np.linspace(edge,p-edge,nphase)],p,d,ing,sgn)
    assert np.isclose(trial[0,0]/sqrt(trial[0,1]),info['z'],rtol=1.e-7,atol=1.e-6), (trial[0],info['z'])
    ok=(trial[1:,1]>0)&(trial[1:,2]>=2)
    off=trial[1:][ok];n=len(off)
    z=off[:,0]/np.sqrt(off[:,1])
    scale=max(1.,float(mad(z)))if n>=20 else 1.
    pos=(1+int(sum(z>=info['z'])))/(n+1)
    inv=(1+int(sum(-z>=info['z'])))/(n+1)
    sector={str(int(s)):total(ev[ev[:,0]==s])['z']for s in np.unique(ev[:,0])}
    consistent=all(v>0 for v in sector.values())
    info.update(phase_count=n,phase_mad=scale,phase_p=pos,phase_inv=inv,off_max=max(z,default=None),off_min=min(z,default=None),sector=sector,consistent=consistent,events=ev.tolist(),adjusted=info['z']/scale,adjdrop=info['drop']/scale,adjsec=info['dsec']/scale)
    info['passed']=bool(info['n']>=2 and info['nsec']>=2 and info['adjusted']>=5 and info['adjdrop']>=2.5 and n>=512 and pos<.002 and -min(z)<info['z'] and consistent)
    return info
def control():
    g=5262666416118954368
    plan=read(F/f'predictions/{g}.json')
    for method in ['gaussian','aperture']:
        raw=[]
        for sec in [97,98]:
            p=F/f'heldout/{g}_s{sec:03d}.npz'
            assert sha(p)==read(p.with_suffix('.json'))['extracted_sha256']
            with np.load(p) as h:
                data={k:x for k,x in h.items()};data['time']=data.pop('t')
                v,m=extract(data,method)
            assert v
            raw.append((sec,*v))
        for nphase in [1024,2048]:
            out=fixed(raw,plan['t0_btjd'],plan['period_days'],plan['duration_hours'],nphase=nphase)
            print('REUSED CONTROL',plan['tic'],method,nphase,out['n'],out['depth']*1e6,out['z'],out['adjusted'],out['adjdrop'],out['passed'])
            if nphase==1024 and method=='aperture':
                assert abs(out['z']-read(F/f'heldout/{g}_test.json')['z'])<1.e-6
def train(idx,ii,work):
    g=list(work)[idx-1];r,ls=work[g];q=saved(g,'checks');a=q['tests'][ii];tic=q['metrics']['tic']
    ep,p,d=[a[k]for k in ['epoch','period','dur']]
    dest=Path('cut_checks');dest.mkdir(exist_ok=True)
    print('SAME EXPOSURES',idx,tic,p,d,a['depth']*1e6,a['adjusted'],flush=True)
    info={}
    for method in ['gaussian','aperture']:
        rows=[];stats={}
        for s,cam,h,k in ls:
            fn=C/f'{g}_{s}.npz'
            if not fn.exists():continue
            rec=read(fn.with_suffix('.json'))
            assert rec['role']==k and rec['s']==s and rec['split']==SPLIT and sha(fn)==rec['sha256']
            with np.load(fn)as f:
                v,stats[s]=extract(f,method)
            if v:rows.append((s,*v))
        if not rows:continue
        out=fixed(rows,ep,p,d,sgn=a['sign'])
        print(method,'covered',out['n'],'files',len(rows),'depth',round(out.get('depth',0)*1.e6),'z',round(out.get('z',0),2),'adj',round(out.get('adjusted',0),2),'by sector',{k:round(v,2)for k,v in out.get('sector',{}).items()},flush=True)
        info[method]=dict(photometry=stats,score=out)
    dump(dict(tic=tic,period=p,ep=ep,d=d,index=ii,results=info),dest/f'{g}_{ii}.json.gz')
if __name__=='__main__':
    if sys.argv[1]=='control':control()
    else:
        w=jobs()
        for key in sys.argv[1:]:train(*map(int,key.split('.')),w)
