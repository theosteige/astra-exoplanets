"""Time- and catalogue-only KPF feasibility test. A proposal labels nights, never grants access."""
from kp_retry import *
YEAR=365.2568983
# Additional inventory, not fitted measurements. One nuisance clock per listed alias family.
ADD={
 'k01':[('spin',42.4),('spin-alt',45.06)],
 'k02':[('spin',42.3),('spin-alt',22.83),('d-alt',46.743),('h-alt',1842.),('h-alt',2090.)],
 'k03':[('spin',56.16),('candidate',215.)],
 'k04':[('annual-published',357.),('activity',3390.)],
 'k05':[('spin',116.),('spin-alt',122.)],
 'k06':[('community',1.1188024)]}
def obs(r):
    j=r['id'];fname=P/'dates'/(j+'.csv.gz');a=read(fname)
    meta=json.loads((P/'dates'/(j+'.json')).read_bytes())
    if meta['extracted']!=dig(fname)or meta['allocation']!=META:raise ValueError('time digest')
    if len(a)!=int(r['n'])or any(x['targname']!=r['label']or num(x['offset_arcsec'])>=90. for x in a):raise ValueError('row identity')
    t,ok,h=prior_clear(r,a)
    if any(np.diff(t)<-.001):raise ValueError('exposure order')
    n=np.unique(h[ok]);w=np.array([np.mean(t[h==g])for g in n])
    if np.min(np.diff(w))<=.55:raise ValueError('independent group')
    return a,t,ok,h,n,w
def controls(r):
    return [x for x in read(P/'controls.csv')if r['tic']and x['tic_id']==r['tic']]
def hill(r,p,mp,ecc,extra=False):
    import math
    # Orbital excursion separations in mutual Hill radii at the tabulated masses.
    # Circular test body; e=0 if unavailable. Not a dynamical proof.
    c=controls(r)
    if extra and r['id']=='k03':c=c+[dict(pl_orbper='215',pl_bmasse='3.89',pl_orbeccen='0')]
    a=p**(2/3);m=num(r['mass']);out=np.full_like(p,np.inf)
    for x in c:
        b=num(x['pl_orbper'])**(2/3);e=num(x['pl_orbeccen'],0.)if ecc else 0.
        R=.5*(a+b)*((mp+num(x['pl_bmasse'],10.))/(3.*m*332946.))**(1/3)
        sep=np.where(a<b,b*(1.-e)-a,a-b*(1.+e))/R
        out=np.minimum(out,sep)
    return out
def aliases(r,p):
    src=[(z['pl_name'],num(z['pl_orbper']))for z in controls(r)]+ADD[r['id']]
    def vert(k,q):return [(k+'*'+str(a)+'+'+str(s)+'/yr',abs(a/q+s/YEAR))for a in (.5,1.,2.)for s in (-1,0,1)]
    c=[('year',1./YEAR),('half-year',2./YEAR),('synodic-month',1./29.53059),('sidereal-month',1./27.32166)]
    for k,q in src:c.extend(vert(k,q))
    f=np.array([freq for label,freq in c])
    z=np.abs(1./p[:,None]-f)
    j=np.argmin(z,axis=1)
    return z[np.arange(len(j)),j],np.array([x[0]for x in c])[j]
def nuisance(r):
    clocks=[num(x['pl_orbper'])for x in controls(r)]
    if r['id']=='k03':clocks.append(215.)
    if r['id']=='k06':clocks.append(1.1188024)
    return clocks
def geometry(t,r,p,clocks):
    dt=t-np.mean(t);x=dt/np.ptp(dt)
    base=[np.ones_like(dt),x]
    if any(q>=800 for q in clocks):base.append(x*x)
    for q in clocks:
        if q>=800.:continue
        a=2*np.pi*dt/q;base.extend([np.cos(a),np.sin(a)])
    if len(base)+3>len(t):raise ValueError('too few independent nights')
    Q=np.linalg.qr(np.column_stack(base),mode='reduced')[0]
    ph=dt[:,None]/p;u=np.sin(2.*np.pi*ph);v=np.cos(2.*np.pi*ph)
    u-=Q@(Q.T@u);v-=Q@(Q.T@v)
    a,b,c=np.sum(u*u,axis=0),np.sum(v*v,axis=0),np.sum(u*v,axis=0)
    low=(a+b-np.hypot(a-b,2*c))/len(t)
    phase=np.sort(ph%1.,axis=0);gap=np.max(np.diff(np.vstack((phase,phase[0]+1.)),axis=0),axis=0)
    return dict(eff=np.maximum(0.,low),gap=gap,n=len(t),span=np.ptp(dt))
def splits(n,clocks):
    k=len([x for x in clocks if x<800])*2+int(any(x>=800 for x in clocks))+2
    for count in sorted(set(round(f*n)for f in [.31,.34,.37,.40])):
        if count<max(11,k+3)or n-count<max(20,k+4):continue
        yield 'chronological',np.arange(n)>=n-count
        left=count//2;right=count-left
        for i in range(0,n-count-2,max(1,n//12)):
            for j in range(i+left+2,n-right+1,max(1,n//12)):
                h=np.zeros(n,bool);h[i:i+left]=True;h[j:j+right]=True
                yield 'two blocks',h
def evaluate(t,r,p,controls,mask):
    d,h=[geometry(s,r,p,controls)for s in (t[~mask],t[mask])]
    valid=(d['gap']<=.35)&(h['gap']<=.37)&(d['eff']>=.23)&(h['eff']>=.18)&(d['span']>=2*p)&(h['span']>=p)
    s=K(10.,p,num(r['mass']))
    sd=s*np.sqrt(.5*d['n']*d['eff'])/5.
    sh=s*np.sqrt(.5*h['n']*h['eff'])/3.
    return valid,d,h,sd,sh
def choose(t,r):
    p=np.geomspace(num(r['pin']),num(r['pout']),161)
    dg,_=aliases(r,p);g=hill(r,p,10.,True,True)
    c=nuisance(r);scores=[]
    for label,h in splits(len(t),c):
        v,a,b,x,y=evaluate(t,r,p,c,h)
        geom=v&(g>=2.*np.sqrt(3.))
        safe=geom&(dg*a['span']>=.5)
        score=(np.minimum(2.,np.minimum(x,y))*(.7*safe+.3*geom)).mean()+.02*geom.mean()+.02*(label=='chronological')
        scores.append((score,label,h))
    best=max(scores,key=lambda z:z[0])
    match=[s for s in scores if s[1]=='chronological']
    return [best,max(match,key=lambda z:z[0])],len(scores)
def fmt(x):
    return round(float(x),9)if np.isfinite(x)else ''
def run():
    if (P/'science_lock.json').exists():raise FileExistsError
    hosts=authorized(META);indices=[];results=[];trials=[];dist=[];seen=set();handles=set()
    for r in hosts:
        key=r['id'];a,t,ok,g,n,w=obs(r)
        for x in a:
            if x['koaid']in seen or x['filehand']in handles:raise ValueError('repeat exposure')
            seen.add(x['koaid']);handles.add(x['filehand'])
        hist=[x for x in read(P/'historical.csv.gz')if x['host']==r['host']]
        if key=='k00':continue
        p=np.geomspace(num(r['pin']),num(r['pout']),1401)
        designs,count=choose(w,r)
        dgap,names=aliases(r,p)
        hill10=hill(r,p,10.,True,True);hill3=hill(r,p,3.,True,True)
        for pos,(score,kind,held) in enumerate(designs):
            v,d,h,xd,xh=evaluate(w,r,p,nuisance(r),held)
            allowed=dgap*d['span']>=.5
            safe=v&(hill10>=2*np.sqrt(3.))&allowed
            safe3=v&(hill3>=2*np.sqrt(3.))&allowed
            if np.any(safe):
                ix=int(np.argmax(safe*np.minimum(xd,xh)))
                best={'p_opt':fmt(p[ix]),'sig_d':fmt(xd[ix]),'sig_h':fmt(xh[ix]),'sig_10':fmt(min(xd[ix],xh[ix]))}
            else:best=dict(p_opt='',sig_d='',sig_h='',sig_10='')
            a3=fmt(.3*np.max(np.minimum(xd,xh)*safe3))if safe3.any()else ''
            res=dict(id=key,host=r['host'],rank='proposed'if pos==0 else 'chronological',designs=count,kind=kind,n_all=len(a),n_mask=len(a)-int(np.sum(ok)),nd=d['n'],nh=h['n'],span_d=fmt(d['span']),span_h=fmt(h['span']),n_geom=int(v.sum()),n_hill10=int(sum(hill10>=2*np.sqrt(3.))),n_clear10=int(safe.sum()),n_clear3=int(safe3.sum()),sig_3=a3,**best)
            results.append(res)
            if pos:continue
            print(r['host'],kind,d['n'],h['n'],res['n_geom'],res['n_clear10'],a3,best['sig_10'],best['p_opt'],flush=True)
            mask=np.isin(g,n[held]);td,th=t[ok&~mask],t[ok&mask]
            mindiff=float(np.min(np.abs(td[:,None]-th)))
            assert mindiff>.55
            for bank in sorted({x['bank']for x in hist}):
                past=np.array([num(x['jd'])for x in hist if x['bank']==bank])
                a0=np.min(abs(td[:,None]-past));a1=np.min(abs(th[:,None]-past));assert min(a0,a1)>.6
                dist.append(dict(id=key,bank=bank,hist=len(past),min_d=fmt(a0),min_h=fmt(a1),d_h=fmt(mindiff)))
            for j,z in enumerate(a):
                indices.append(dict(id=key,koaid=z['koaid'],group=g[j],proposal='exclude'if not ok[j]else 'reserve'if mask[j]else 'discovery'))
            for j,y in enumerate(p):
                trials.append(dict(id=key,period=fmt(y),geometry=int(v[j]),hill10=fmt(hill10[j]),hill3=fmt(hill3[j]),competitor=names[j],rayleigh=fmt(dgap[j]*d['span']),gap_d=fmt(d['gap'][j]),gap_h=fmt(h['gap'][j]),eff_d=fmt(d['eff'][j]),eff_h=fmt(h['eff'][j]),sig_d=fmt(xd[j]),sig_h=fmt(xh[j]),clear10=int(safe[j]),clear3=int(safe3[j])))
    assert len(seen)==len(handles)==3463 and len(indices)==3417
    write(P/'prospects.csv',results);write(P/'phase.csv.gz',trials);write(P/'proposals.csv.gz',indices);write(P/'distance.csv',dist)
if __name__=='__main__':run()
