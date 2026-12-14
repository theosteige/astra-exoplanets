"""Frozen, sign-symmetric, calendar-conditioned Doppler search on GJ 4274."""
from jr_release import *
from types import SimpleNamespace
from scipy.stats import f as fisher
import sp_reduce
from scipy.linalg import solve_triangular
REFJD=2460000.
FLOOR=4.8
PRIMARY=('wapiti','plain')
AUX=('constant','activity','annual','seasons','red7','red28','magnetic','weighted','equal','shorter','longer')
RADIUS=np.array([.19,.1903]);STELLAR=.18
CALLS=('rv','dtemp','bl')
def fit_ledger(a):
    f=OBS/(a['key']+'.csv')
    v=read(f);identity(a,v,a['science'])
    return {x['recno']:x for x in v}
def load_disc(first,second):
    selected=valid(first,second);by={}
    for t in selected['projections']:
        key=t['key'];f=OBS/(key+'.csv');info=json.loads(f.with_suffix('.json').read_bytes())
        if info['allocation']!=first or info['release']!=second or info['digest']!=dig(f):raise ValueError('observation receipt')
        by[key]=fit_ledger(t)
    rows=[]
    for x in read(J/'schedule.csv'):
        if x['role']!='D'or not x['rv_index']:continue
        a=by['rv'][x['rv_index']];h=by['dtemp'][x['dtemp_index']];g=by['bl'].get(x['bl_index'],{})
        cells=dict(night=int(x['night']),id=int(x['rv_index']),t=num(x['rv_bjd']),y=num(a['RV']),err=num(a['e_RV']),
            v1=num(a['V1']),v2=num(a['V2']),v3=num(a['V3']),berv=num(a['BERV']),temp=num(h['dtemp']),etemp=num(h['e_dtemp']),
            bl=num(g.get('Bl')),ebl=num(g.get('e_Bl')),ep2=int(x['legacy_ep2_or_undated']),other=int(x['other_sp_D']))
        if not np.isfinite([cells[k]for k in ['t','y','err','v1','v2','v3','berv','temp']]).all()or cells['err']<=0:raise ValueError('quality')
        rows.append(cells)
    if len(rows)!=57:raise ValueError('D nights')
    return frame(rows)
def frame(rows):
    q={k:np.asarray([z[k]for z in rows])for k in rows[0]}
    q.update(y=q['y']-np.median(q['y']),season=np.r_[0,np.cumsum(np.diff(q['t'])>100.)])
    return SimpleNamespace(**q)
def slice_frame(x,m):
    return SimpleNamespace(**{k:v[m]for k,v in vars(x).items()})
def pull_old():
    # Only the 2,407 previously opened discovery products. This is a duplicate reduction check.
    digest=json.loads(Path('spirou/discovery_data/receipt.json').read_bytes())
    b=gzip.decompress(Path('spirou/headers.jsonl.gz').read_bytes())
    if sha(b)!=digest['sha256']or digest['total']!=2407:raise ValueError('discovery digest')
    rows=[json.loads(z)for z in b.splitlines()];idx={r['key']:r for r in read('spirou/allocation.csv.gz')if r['decision']=='D'}
    if {x['key']for x in rows}!=set(idx)or len(rows)!=len(idx)or len(rows)!=2407:raise ValueError('discovery identity')
    for x in rows:
        if x['seal']!=digest['registration']or any(str(x[k])!=idx[x['key']][k]for k in ('id','uri','night','star')):raise ValueError('old products')
    objects=sorted({z['star']for z in idx.values()});old={name:sp_reduce.series(rows,idx,name)[0]for name in objects}
    if len(old['GJ4274'].t)!=60:raise ValueError('old extraction')
    return old
def scale(v):
    if np.isfinite(v).sum()<3:raise ValueError('missing activity')
    center=np.nanmedian(v);sd=np.nanstd(v)
    if sd<1.e-13:raise ValueError('zero variance')
    return np.nan_to_num((v-center)/sd)
def trig(t,p):
    theta=(t-REFJD)*2*np.pi/p
    return np.column_stack([np.cos(theta),np.sin(theta)])
def make(x,mode='wapiti',omit=None):
    t=x.t;v=[np.ones(len(t))]
    if mode=='seasons':v.extend((x.season==z).astype(float)for z in np.unique(x.season)[1:])
    elif mode!='constant':v.append(scale(t))
    for z,p in enumerate(KNOWN):
        if omit==z:continue
        if mode=='shorter':p-=[.0001,.32][z]
        if mode=='longer':p+=[.0001,.32][z]
        v.extend(trig(t,p).T)
    if mode not in ('plain','apero'):v.extend([scale(x.v1),scale(x.v2),scale(x.v3)])
    if mode=='annual':v.extend(trig(t,365.2568983).T)
    if mode=='magnetic':
        v.extend([scale(x.temp),scale(x.bl),scale(x.berv)])
        if (~np.isfinite(x.bl)).any():v.append((~np.isfinite(x.bl)).astype(float))
    if mode=='activity':
        for p in (4.57,2.285):v.extend(trig(t,p).T)
    if mode=='apero':v.extend([scale(x.berv),scale(x.water)])
    raw=np.column_stack(v)
    sd=np.full(len(t),5.2)if mode=='equal'else np.hypot(x.err,1.5 if mode=='weighted'else FLOOR)
    C=np.diag(sd**2)
    if mode in ('red7','red28'):
        C+=3.**2*np.exp(-abs(t[:,None]-t[None,:])/float(mode[3:]))
    W=solve_triangular(np.linalg.cholesky(C),np.eye(len(t)),lower=True)
    A=W@raw
    if np.linalg.matrix_rank(A)!=A.shape[1]:raise ValueError('singularity')
    M=np.eye(len(t))-A@np.linalg.pinv(A);P=M@W
    return SimpleNamespace(t=t,y=x.y,A=A,W=W,M=M,P=P,r=P@x.y,dof=len(t)-A.shape[1],mode=mode,n=len(t),x=x)
def estimate(a,p,template=None):
    F=trig(a.t,p)if template is None else np.atleast_2d(template).T
    Z=a.P@F;inv=np.linalg.pinv(Z.T@Z);coef=inv@Z.T@a.r;res=a.r-Z@coef
    dof=a.dof-F.shape[1];gain=(Z@coef)@(Z@coef);var=res@res/dof
    if template is not None:
        amp=float(coef[0]);err=float(np.sqrt(var*inv[0,0]))
        return dict(K=amp,err=err,z=amp/err)
    Khat=np.linalg.norm(coef);u=coef/max(Khat,1.e-12);phi=float(np.arctan2(coef[1],coef[0])/(2*np.pi)%1)
    return dict(P=p,cos=coef[0],sin=coef[1],amp=Khat,err=np.sqrt(var*u@inv@u),phase=phi,Q=np.sqrt(gain/var),dof=dof,pfixed=fisher.sf(gain/(2*var),2,dof),
                msini=Khat/K(1.,p,STELLAR),rms=np.std(solve_triangular(a.W,res,lower=True)))
def transfer(a,pk):
    p=pk['P'];wave=trig(a.t,p)@np.array([pk['cos'],pk['sin']])/pk['amp']
    q=estimate(a,p,wave);neg=estimate(a,p,-wave)
    if abs(q['z']+neg['z'])>1.e-7:raise ValueError('sign')
    return dict(directed=q['K'],directed_err=q['err'],z=q['z'],inverted=neg['z'])
def scan_grid(t):
    star=next(s for s in read(J/'stars.csv')if s['hostname']==HOST)
    alt=next(s for s in read('spirou/guard.csv')if s['target_name']=='GJ4274')
    lo=min(num(star['pin']),num(alt['pin']));hi=max(num(star['pout']),num(alt['pout']))
    n=1+int(np.ceil(12*np.ptp(t)*(1/lo-1/hi)))
    return 1/np.linspace(1/hi,1/lo,n)
def paired_basis(a,periods):
    z=(a.t[:,None]-REFJD)*2*np.pi/periods
    L=a.P@np.cos(z);R=a.P@np.sin(z)
    L/=np.linalg.norm(L,axis=0);R-=L*(L*R).sum(axis=0);R/=np.linalg.norm(R,axis=0)
    return L.T,R.T
def power(a,lr,r=None):
    q=a.r if r is None else r;L,R=lr
    gain=(L@q)**2+(R@q)**2;base=(q*q).sum(axis=0)
    return np.sqrt((a.dof-2)*gain/np.maximum(base-gain,1.e-18))
def peak_list(periods,values,t,n=12):
    chosen=[]
    for i in np.argsort(values)[::-1]:
        if (i>0 and values[i-1]>values[i])or(i+1<len(values)and values[i+1]>values[i]):continue
        if any(abs(1/periods[i]-1/periods[k])*np.ptp(t)<.75 for k in chosen):continue
        chosen.append(int(i))
        if len(chosen)==n:break
    return chosen
def checks(x):
    out=[]
    for mode in (*PRIMARY,*AUX):
        for j,(p,t0)in enumerate(zip(KNOWN,T0)):
            a=make(x,mode,j);q=estimate(a,p);pos=np.sin(2*np.pi*(x.t-t0)/p)
            fwd=estimate(a,p,-pos);inv=estimate(a,p,pos)
            if abs(fwd['z']+inv['z'])>1.e-7:raise ValueError('signed control')
            out.append(dict(track=mode,planet='bc'[j],reference=KV[j],canonical=fwd['K'],canonical_z=fwd['z'],opposite=inv['K'],opposite_z=inv['z'],se=inv['err'],**q))
    return out
def synthetic():
    nights=[z for z in read(J/'schedule.csv')if z['role']=='D'and z['rv_index']]
    rng=np.random.default_rng(14742);synt=[]
    for z in nights:
        t=num(z['rv_bjd']);u=rng.normal(size=7);y=sum(k*np.sin(2*np.pi*(t-t0)/p)for p,t0,k in zip(KNOWN,T0,KV))
        synt.append(dict(night=int(z['night']),t=t,y=y+u[0]*1.25+6.3*np.cos(2*np.pi*(t-REFJD)/24.675),err=2.,v1=u[1],v2=u[2],v3=u[3],berv=u[4],temp=u[5],bl=u[6],ep2=int(z['legacy_ep2_or_undated']),other=int(z['other_sp_D'])))
    return frame(synt)
if __name__=='__main__':
    x=synthetic();periods=scan_grid(x.t);print('synthetic',len(periods),periods[-1],periods[0])
    for k in PRIMARY:
        a=make(x,k);v=power(a,paired_basis(a,periods));i=np.argmax(v);q=estimate(a,periods[i])
        print(k,v[i],q['Q'],q['P'],q['amp'],transfer(a,q)['z'])
        assert abs(v[i]-q['Q'])<1.e-6 and abs(q['P']-24.675)<.07
    print(len(checks(x)))
