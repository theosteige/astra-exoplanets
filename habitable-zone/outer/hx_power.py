"""Timing-only window and formal power for independent instrument designs."""
from hx_nights import *
from nv_roster import hz,K
from scipy.linalg import orth
INNER={ID1:3.3366496,ID2:13.475853}
ROT={ID1:21.54,ID2:31.}
CONTROL={ID1:8.21,ID2:1.57}
def factors(key):
    ps=[x for x in read(HXR/'public/known.csv.gz')if x['tic_id']=='TIC '+{ID1:'19028197',ID2:'37749396'}[key]]
    q,=[x for x in ps if x['default_flag']=='1']
    a=next(x for x in hosts()if x['id']==key)
    m,R,T=[num(q[k])for k in ('st_mass','st_rad','st_teff')]
    hz0=hz(R,m,T)
    opt=[(hz0[0],hz0[-1]),(num(a['pin']),num(a['pout']))]
    if key==ID1:opt.append(tuple(hz(.48,.51,3652.)[[0,-1]]))
    return dict(mass=m,R=R,T=T,lo=max(x[0]for x in opt),hi=min(x[-1]for x in opt),primary=hz0.tolist(),reference=[list(s)for s in opt])
def assemblies(key,clock,indices,amount=0):
    D=[];T=[];all_d=[];v=[x for x in indices if x['id']==key]
    for r in clock:
        if r['id']!=key:continue
        if r['source']=='rvbank'and r['role']in ('G1','old'):D.append(r)
        if r['source']=='daceB'and r['role']=='B1':D.append(r)
    aggr=defaultdict(list)
    for r in v:
        if r['classification']=='blocked':continue
        if r['source']=='new25':
            if key==ID1 and r['classification']=='new':aggr[r['night']].append(r)
            else:D.append(r)
        if key==ID2 and r['inst'].startswith('PFS')and r['classification']=='new':T.append(r)
    if aggr:
        nights=sorted(aggr)
        if amount=='all':ix=[]
        elif amount=='early':ix=[j for j in range(10)]
        elif amount=='spread':ix=np.rint(np.linspace(0,len(nights)-1,9)).astype(int).tolist()
        else:raise ValueError('method')
        for i,n in enumerate(nights):(D if i in ix else T).extend(aggr[n])
    def test(v,w):
        return min((abs(num(r['jd'])-num(q['jd']))for r in v for q in w),default=np.inf)
    if test(D,T)<=.60:raise ValueError('arms collide')
    reserved=[r for r in clock if r['id']==key and r['role']in ('B2','G2')]
    if test(D+T,reserved)<=.60:raise ValueError('reserved')
    if {r['night']for r in reserved}&{r['night']for r in D+T}:raise ValueError('shared')
    return D,T
def series(rows):
    by=defaultdict(list)
    for r in rows:by[(r['night'],r['inst'])].append(num(r['jd']))
    items=sorted([(np.mean(v),i)for (n,i),v in by.items()]);return np.array([x[0]for x in items]),np.array([x[1]for x in items])
def sig(key,rows,periods,phase=False,noise=3.,control=False):
    t,i=series(rows);t=t-2457000.
    u=np.column_stack([i==k for k in sorted(set(i))])
    def wave(p):return np.column_stack([np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)])
    A=[u,(t/365.)[:,None],wave(ROT[key])]
    if not control:A.append(wave(INNER[key]))
    if key==ID1:A.append(wave(INNER[key]/2))
    a=orth(np.column_stack(A))
    theta=2*np.pi*t[None,:]/periods[:,None]
    cs=np.stack([np.cos(theta),np.sin(theta)],axis=-1)
    Z=cs-a@(a.T@cs);eig=np.linalg.eigvalsh(Z.transpose(0,2,1)@Z)
    return np.sqrt(np.maximum(eig,0.))/noise,len(t)
def geometry(log):
    clk=read(HXR/'audit/clock.csv');ind=read(HXR/'audit/index.csv')
    obs=[];xtra=[]
    for key in SELECTION:
        h=factors(key);p=1./np.linspace(1/h['hi'],1/h['lo'],500)
        for design in (['all','early','spread']if key==ID1 else['pfs']):
            D,T=assemblies(key,clk,ind,design)
            xtra.extend(dict(design=design,arm=label,**{k:r[k]for k in ['id','source','uid','inst','jd','night']})for label,sel in [('D',D),('T',T)]for r in sel)
            for arm,r in [('D',D),('T',T)]:
                t,i=series(r);n=len(t);ng=Counter(i)
                for noise in [2.,3.,4.]:
                    sig0,_=sig(key,r,p,noise=noise);s,m=sig(key,r,np.array([INNER[key]]),noise=noise,control=True)
                    for mass in [3.,10.]:
                        amp=K(mass,p,h['mass']);z=amp*np.sqrt(np.mean(sig0**2,axis=1));m0=np.quantile(z,[.1,.5,.9])
                        obs.append(dict(id=key,design=design,arm=arm,n=len(r),nights=n,span=round(np.ptp(t),2),instruments=' '.join(k+'='+str(v)for k,v in sorted(ng.items())),noise=noise,mass=mass,z10=round(m0[0],2),z50=round(m0[1],2),z90=round(m0[2],2),worst_med=round(np.median(sig0[:,0]*amp),2),control=round(CONTROL[key]*np.sqrt(np.mean(s**2)),2)))
                        if mass==10 and noise in (2.,3.):print(*list(obs[-1].values()))
    write(log/'geometry.csv',obs);write(log/'plans.csv',xtra);jwrite(log/'stellar.json',{k:factors(k)for k in SELECTION})
if __name__=='__main__':geometry(HXR/'audit')
