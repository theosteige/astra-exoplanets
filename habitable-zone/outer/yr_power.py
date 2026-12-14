"""Time-only model leverage with and without published aliases, jitter and additional offsets."""
from yr_screen import *
NOISE={S:dict(SP=8.,VIS=15.,MX=6.),G:dict(HN=2.25,VIS=2.5),A:dict(HN=2.5,VIS=2.5),F:dict(VIS=3.,MX=3.)}
CLOCKS={S:[2.704,1.352,2.704/3.],G:[14.628,77.8],A:[86.58,21.1,30.],F:[1.88052,15.53248]}
STRESS={S:[2.6869,2.6869/2.,2.6869/3.],G:[73.9,84.,38.9],A:[43.29,10.55,28.8],F:[45.,22.5]}
def nights(rows):
    q=defaultdict(lambda:defaultdict(list))
    for r in rows:
        if r['role']=='X'or r['star']not in NOISE or r['inst']not in NOISE[r['star']]:continue
        q[(r['star'],r['role'],r['inst'])][int(r['night'])].append(num(r['jd']))
    return {k:np.asarray([np.mean(v[t])for t in sorted(v)])for k,v in q.items()}
def design(t,star,inst,stress):
    x=(t-t.mean())/max(np.ptp(t),1.)
    z=[np.ones_like(t),x]
    if inst=='MX'and star==S:
        # The published MX runs may have different zero points.
        runs=np.cumsum(np.r_[0,np.diff(t)>38.])
        z.extend((runs==j)*1. for j in np.unique(runs)[1:])
    if stress and len(t)>55:
        z.extend([x*x,np.sin(t*(2*np.pi/365.25)),np.cos(t*(2*np.pi/365.25))])
    for p in CLOCKS[star]+(STRESS[star]if stress else[]):
        if p in STRESS[star]and len(t)<=25:continue
        ph=(t-2459000.)*(2*np.pi/p);z.extend([np.sin(ph),np.cos(ph)])
    return np.array(z).T
def geom(t,star,inst,p,stress):
    z=design(t,star,inst,stress)
    ph=(t[:,None]-2459000.)*(2*np.pi/p)
    a=np.stack([np.sin(ph),np.cos(ph)],axis=2).reshape((len(t),-1))
    res=(a-z@np.linalg.lstsq(z,a,rcond=1.e-10)[0]).reshape(len(t),len(p),2)
    theta=(np.arange(48)+.5)*np.pi/48.
    return np.sum((res[:,:,0,None]*np.cos(theta)+res[:,:,1,None]*np.sin(theta))**2,axis=0)
def bands(star,p,span):
    # Independent of the velocity data. Conservative planning mask only.
    f=1./p;veto=np.zeros(len(f),bool)
    if star==S:
        for a in range(1,7):
            for d in [-2.,-2.005476,-1.,-1.002738,0.,1.,1.002738,2.,2.005476]:
                for y in [-2.,-1.,0.,1.,2.]:
                    x=a/2.685+d+y/365.25;z=a/2.718+d+y/365.25
                    veto|=(f>=min(abs(x),abs(z))-1./span)&(f<=max(abs(x),abs(z))+1./span)
    else:
        for base in CLOCKS[star]+STRESS[star]:
            for a in [.5,1.,2.]:
                for y in range(-2,3):
                    delta=max(.013/base,1./span)
                    veto|=np.abs(f-abs(a/base+y/365.25))<=delta
        if star==G:veto|=p>=70.
        if star==A:
            ratio=(p/86.58)**(2./3.)
            veto|=abs(1.-ratio)/(.5*(1.+ratio))<5.*((25.+10.)*3.0035e-6/(3.*.58))**(1./3.)
    return ~veto
def run():
    rows=read(MASK/'schedule.csv.gz');sets=nights(rows);out=[];diag=[]
    for star,noise in NOISE.items():
        z=next(r for r in read(YR/'priority.csv')if r['hostname']==star)
        p=np.geomspace(num(z['pin']),num(z['pout']),360)
        K=.08946*(365.25/p)**(1./3.)*num(z['st_mass'])**(-2./3.)
        ts={(y,i):v for (k,y,i),v in sets.items()if k==star}
        D=np.hstack([v for (y,i),v in ts.items()if y=='D']);R=np.hstack([v for (y,i),v in ts.items()if y=='R'])
        if np.min(abs(D[:,None]-R))<=1.02:raise ValueError('same star')
        ok=bands(star,p,np.ptp(D));diag.append(dict(star=star,minimum_D_R_days=np.min(abs(D[:,None]-R)),D_instrument_nights=len(D),D_calendar_days=len(set(map(int,D))),R_calendar_days=len(set(map(int,R))),narrowest_ratio=np.mean(ok),K3_min=3.*min(K),K3_max=3.*max(K)))
        for stress in [0,1]:
            v={k:geom(t,star,k[1],p,stress)for k,t in ts.items()}
            for scale in [.65,1.,1.6]:
                zz={k:K[:,None]*np.sqrt(x)/(noise[k[1]]*scale)for k,x in v.items()}
                a,r=[np.sqrt(sum(x*x for (s,i),x in zz.items()if s==role))for role in ['D','R']]
                for mass in [1.,3.,5.,8.,10.]:
                    d0=a*mass;t0=r*mass;pass1=(d0>=6.)&(t0>=4.5)
                    out.append(dict(star=star,extra=stress,noise=scale,mass=mass,D=np.median(d0),T=np.median(t0),D10=np.percentile(d0,10),T10=np.percentile(t0,10),D90=np.percentile(d0,90),T90=np.percentile(t0,90),pass64p5=np.mean(pass1),excluding_aliases=np.mean(pass1&ok[:,None]),alias_free=np.mean(ok)))
                    if scale==1. and mass in (3.,8.,10.):print(star,stress,mass,np.round([out[-1][k]for k in ['D','T','pass64p5','excluding_aliases','alias_free']],3))
    save('power.csv',out);save('testability.csv',diag)
if __name__=='__main__':run()
