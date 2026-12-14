"""Premeasurement Fisher geometry including prior planet/rotation subtraction and phase transport."""
from nd_calendar import *
ROT={BA:[142.,71.],LA:[56.15,28.075],NE:[122.],SF:[95.1]}
KNOWN={BA:[2.3402,3.1542,4.1244,6.7392],LA:[12.9394,2946.],NE:[2.616235,15.04],SF:[21.45]}
OTHER={BA:[233.,142./3.,142./4.],LA:[215.,9.869],NE:[14.3],SF:[24.728,13.9]}
PSTAR={BA:[3.1542,.440],LA:[12.9394,1.381],NE:[15.04,3.22],SF:[21.45,1.30]}
NOISE=[(.6,1.),(1.,1.5),(1.5,2.),(2.,2.),(2.5,2.5),(3.5,3.)]
SPLIT=[59000,59800,59945,60120,60220,60310,60450]
MASS=[1.,3.,5.,8.,10.]
def exclude(star,p,span):
    # This approximate mask is for timing comparisons. A future science selection needs full alias tests.
    ok=np.ones(len(p),bool);f=1./p
    for q in KNOWN[star]+OTHER[star]+ROT[star]:
        for k in (.5,1.,2.):
            for y in (-1.,0.,1.):
                for d in (0.,-1.,-1.00273791,1.,1.00273791):
                    delta=max(.8/span,(.025 if q in ROT[star]else .003)*k/q)
                    ok&=abs(f-abs(k/q+y/365.25+d))>delta
    if star==BA:ok&=p>10.
    return ok
def sample(star):
    choices=defaultdict(lambda:defaultdict(list))
    for f in ('neid','vis'):
        for v in read(PLAN/(f+'.csv.gz')):
            if v['star']==star and not v['reject']:choices[v['inst']][int(v['night'])].append(num(v['jd']))
    return {k:(np.asarray(sorted(z)),np.array([np.mean(z[h])for h in sorted(z)]))for k,z in choices.items()}
def nuisance(t,star,inst,stress,no=None):
    x=(t-2459000.)/365.25
    z=[np.ones_like(x),x]
    if inst=='N':
        for cut in [59740.,60130.,60492.]:
            z.append((t>cut+2400000.5)*1.)
    clocks=KNOWN[star]+ROT[star]
    if star==LA and len(t)<55:clocks=[q for q in clocks if q!=2946.]
    if len(t)<35:clocks=KNOWN[star][:] + ROT[star][:1]
    if stress and len(t)>55:
        z.append(x*x)
        clocks=clocks+OTHER[star]+[365.25]
    for q in clocks:
        if q==no:continue
        f=(t-2459000.)*(2*np.pi/q);z.extend([np.sin(f),np.cos(f)])
    return np.array(z).T
def gram(t,star,inst,p,stress,no=None):
    if len(t)==0:return np.zeros((len(p),4,4))
    z=nuisance(t,star,inst,stress,no)
    x=(t[:,None]-2459000.)/365.25;ph=x*365.25*2*np.pi/p
    s,c=np.sin(ph),np.cos(ph)
    a=np.stack([s,c,x*c,-x*s],axis=2).reshape(len(t),-1)
    u,w,_=np.linalg.svd(z,full_matrices=False);b=u[:,w>w.max()*1.e-9]
    r=(a-b@(b.T@a)).reshape(len(t),len(p),4)
    return np.einsum('tai,taj->aij',r,r,optimize=True)
def control(t,star,inst):
    q,amp=PSTAR[star];u=gram(t,star,inst,np.array([q]),False,q)
    return u[0,:2,:2]*amp**2
def recover(gramD,gramR,u,meanR):
    D=np.einsum('hi,pij,hj->ph',u,gramD[:,:2,:2],u)
    R=np.einsum('hi,pij,hj->ph',u,gramR[:,:2,:2],u)
    J=np.zeros((len(u),4,3));J[:,:2,:2]=np.eye(2)[None,...];J[:,2:,2]=u
    fisher=np.einsum('hij,pik,hkl->phjl',J,gramD,J,optimize=True)
    h=np.column_stack([-u[:,1],u[:,0],np.full(len(u),meanR)])
    cov=np.linalg.inv(fisher)
    var=np.einsum('hi,phij,hj->ph',h,cov,h)
    return np.sqrt(np.maximum(0.,D)),np.sqrt(np.maximum(0.,R)),np.sqrt(np.maximum(0.,var))
def score():
    result=[];ctrl=[];roster={x['hostname']:x for x in read(ND/'stars.csv')}
    theta=(np.arange(32)+.5)*np.pi/32
    u=np.column_stack([np.cos(theta),np.sin(theta)])
    for star in (BA,LA,NE):
        c=roster[star];z=sample(star);night,nd=z['N'];v=z['V'][1]
        p=np.geomspace(num(c['pin']),num(c['pout']),320)
        unit=K(1.,p,num(c['st_mass']))[:,None]
        for sn,sv in NOISE:
            vn=control(nd,star,'N');vv=control(v,star,'V')
            for src,g in [('N',vn/sn**2),('V',vv/sv**2),('V+N',vv/sv**2+vn/sn**2)]:
                stats=np.sqrt(np.einsum('hi,ij,hj->h',u,g,u))
                ctrl.append(dict(star=star,period=PSTAR[star][0],K=PSTAR[star][1],N=sn,V=sv,inst=src,nN=len(nd),nV=len(v),z10=np.percentile(stats,10),z=np.median(stats),z90=np.percentile(stats,90)))
        if star==NE:continue
        for stress in [False,True]:
            gv=gram(v,star,'V',p,stress)
            for cut in SPLIT:
                fn=nd[night<cut-1];r=nd[night>=cut+1];d=np.r_[v,fn]
                if len(r)<27:continue
                if min(closest(d,r))<=1.02:raise ValueError('adjacent')
                gn=gram(fn,star,'N',p,stress);gr=gram(r,star,'N',p,stress)
                ok=exclude(star,p,np.ptp(d))[:,None]
                for sn,sv in NOISE:
                    z0,z1,err=recover(gv/sv**2+gn/sn**2,gr/sn**2,u,(r.mean()-2459000.)/365.25)
                    for mass in MASS:
                        k=mass*unit;ds=k*z0;rs=k*z1;pm=err/k;attenuated=rs*np.exp(-.5*pm**2)
                        good=(ds>=6.)&(rs>=4.5)
                        strict=good&(attenuated>=4.5)&(pm<.75)
                        result.append(dict(star=star,stress=int(stress),cut=cut,N=sn,V=sv,mass=mass,ndV=len(v),ndN=len(fn),nr=len(r),minimum_gap=min(closest(d,r)),zD=np.median(ds),zT=np.median(rs),zAtt=np.median(attenuated),phase=np.median(pm),frac=np.mean(good),wphase=np.mean(strict),clear=np.mean(strict&ok),alias_free=np.mean(ok)))
    return result,ctrl
if __name__=='__main__':
    a,c=score();save('power.csv.gz',a);save('controls.csv',c)
    print('PASS',len(a),len(c))
    for r in a:
        if r['N']==2. and r['stress']==0 and r['mass']==(3. if r['star']==BA else 8.):print(r['star'],r['cut'],r['ndN'],r['nr'],np.round([r[k]for k in ['zD','zT','phase','wphase','clear']],3))
    for star in (BA,LA,NE):
        print(star,'V+N',np.round([r['z']for r in c if r['star']==star and r['inst']=='V+N'],2),'N',np.round([r['z']for r in c if r['star']==star and r['inst']=='N'],2))
