"""Keep the all-calendar negative feasibility result and form a separate, target-only proposal."""
from gg_calendar import *
from types import SimpleNamespace as NS
YEAR=365.2568983;EPOCH=2459000.;ROT=24.89;B=604.8;S=.53
PLO=37.62129354806053;PHI=148.01958723056316
def split():
    old,drs,hn=allocate()
    if sum(x['shield']for x in hn)!=12 or sum(x['strict']for x in hn)!=9 or sum(1-x['clean']for x in hn)!=4:raise ValueError('shield')
    forced={x['block']for x in hn if x['shield']}
    for x in hn:
        if not x['clean']:role='X';why='same-target prior'
        elif x['year']==3:role='R';why='final season'
        elif x['block']in forced:role='R';why='strict chain'
        else:role='D';why='early'
        x.update(role=role,reason=why)
    d=[x['t']for x in hn+old if x['role']=='D'];r=[x['t']for x in hn if x['role']=='R']
    locked=[x['t']for x in old if x['role']=='P']
    if len(r)!=57 or len(d)!=175 or len(locked)!=46:raise ValueError('counts')
    if min(abs(t-z)for t in d for z in r+locked)<=1.02:raise ValueError('distance')
    if {x['block']for x in hn if x['role']=='D'}&{x['block']for x in hn if x['role']=='R'}:raise ValueError('contiguous nights')
    if any(x['role']!='R'for x in hn if x['shield']or x['strict']):raise ValueError('strict release')
    for x in hn:x.update(nearest_D=proximity(x['t'],d),nearest_R=proximity(x['t'],r))
    return old,drs,hn
def groups(rows,keys):
    g=defaultdict(list)
    for x in rows:g[tuple(x[k]for k in keys)].append(x)
    return [dict(zip(keys,k),count=len(v),nights=len({r['night']for r in v}),start=min(r['t']for r in v),end=max(r['t']for r in v))for k,v in sorted(g.items())]
def summaries():
    old,drs,hn=split();seasons=[]
    for y in (1,2,3):
        sub=[x for x in hn if x['year']==y]
        m={k:sum(x['role']==k for x in sub)for k in 'DRX'}
        masks={k:sum(x[k]<=(2.1 if k=='missing'else 1.02)for x in sub)for k in ('guard_C2','guard_D','GP_R','GP_X','others','missing','previous')}
        seasons.append(dict(season=y,n=len(sub),first=min(x['t']for x in sub),last=max(x['t']for x in sub),**m,**masks,shield=sum(x['shield']for x in sub),strict=sum(x['strict']for x in sub)))
    return {'optical.csv':old,'harps.csv':drs,'hn.csv':hn,'seasons.csv':seasons,'groups.csv':groups(old,['arm','role','reason'])}
def profiles(t,p):
    a=2.*np.pi*(np.asarray(t)-EPOCH)/p;return np.column_stack([np.cos(a),np.sin(a)])
def unitK(p,m=S):return .08946*(365.25/np.asarray(p))**(1./3.)*m**(-2./3.)
def tests(prev,hn,which):
    n=defaultdict(list)
    if which=='D':
        for x in prev:
            if x['role']=='D':n[(x['arm'],x['night'])].append(x['t'])
    for x in hn:
        if (which=='D'and x['role']=='D')or(which=='R'and x['role']=='R')or(which=='last'and x['year']==3 and x['role']=='R')or (which=='shield'and x['shield'])or(which=='strict'and x['strict']):n['H',x['night']].append(x['t'])
    v=sorted((np.mean(t),arm)for (arm,_),t in n.items())
    return np.array([t for t,a in v]),np.array([a for t,a in v])
def calendar_model(t,a,which,hard):
    u=(t-np.mean(t))/np.ptp(t)
    X=[1.*(a==k)for k in sorted(set(a))]
    if which in ('shield','strict'):
        X.append(u);return np.column_stack(X)
    if which=='last':
        X.extend([u,u*u])
    else:
        X.extend(profiles(t,B).T)
        if which=='D' or hard:X.extend(profiles(t,B/2.).T)
        if which=='D':X.extend([u,*(u[:,None]*profiles(t,B)).T])
    X.extend(profiles(t,ROT).T);X.extend(profiles(t,ROT/2.).T)
    if hard:
        X.extend(profiles(t,23.8).T)
        if which=='D':X.extend(profiles(t,4.4762).T)
        else:X.extend([u,u*u])
    return np.column_stack(X)
def power():
    from scipy.special import ndtr
    from scipy.stats import ncx2
    prev,_,hn=split();rows=[]
    f=np.linspace(1./PHI,1./PLO,513)
    ph=np.pi*np.arange(32)/32.;w=np.vstack([np.cos(ph),np.sin(ph)])
    for which in ('D','R','last','shield','strict'):
        t,a=tests(prev,hn,which)
        wt=np.array([dict(H=1.,V=1.3,K=1.9,J=1.45)[i]for i in a])
        for hard in [False,True]if which not in ('strict','shield')else[False]:
            X=calendar_model(t,a,which,hard)/wt[:,None]
            U1,d,_=np.linalg.svd(X,full_matrices=False);U0=U1[:,d>d[0]*1.e-10]
            norm=[]
            for freq in f:
                m=profiles(t,1./freq)/wt[:,None];norm.append(np.linalg.norm((m-U0@(U0.T@m))@w,axis=0))
            z=np.array(norm)*unitK(1./f)[:,None]
            for noise in (1.5,2.,3.,4.):
                for mass in (3.,5.,8.,10.):
                    s=z*mass/noise;bound=5.3 if which=='D'else 3.5
                    p=ncx2.sf(bound**2,2,s*s)if which=='D'else ndtr(s-bound)
                    rows.append(dict(role=which,n=len(t),rank=U0.shape[1],strict=int(hard),sigma=noise,mass=mass,z10=np.quantile(s,.1),z50=np.median(s),z90=np.quantile(s,.9),power=np.mean(p)))
    return rows
def save():
    v=summaries();v['power.csv']=power();OUT.mkdir(exist_ok=True)
    for k,q in v.items():
        if (OUT/k).exists():raise ValueError('prior')
        write(OUT/k,q)
    print((OUT/'seasons.csv').read_text())
    for r in v['power.csv']:
        if r['sigma']==2. and (r['role']in ('D','R')or r['mass']==8.):print(r['role'],r['mass'],r['strict'],round(float(r['z50']),2),round(float(r['power']),2))
if __name__=='__main__':save()
