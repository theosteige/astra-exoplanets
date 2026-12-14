"""Compare public-host geometry with exclusions for known, disputed and strongly interacting orbits."""
from xg_inventory import *
def live():
    if (X/'allocation.json').exists():raise ValueError('sealed')
EXTRA={
 139754153:[('GJ 832 c disputed',35.68,.10,5.4,.18)],
 200385493:[('Kapteyn b disputed',48.616,.039,4.8,.21)],
 322347050:[('GJ 3378 b older alias',24.728,.056,5.26,0.)]}
def prepare_priors():
    live()
    x=read(X/'pscomppars.csv.gz')
    y=read(X/'ps.csv.gz')
    if any(dig(X/(f+'.csv.gz'))!=json.loads((X/(f+'.json')).read_bytes())['static']for f in ['pscomppars','ps']):raise ValueError('NASA receipt')
    ref=[]
    for t in x:
        k=int(t['tic_id'].split()[-1]);p=num(t['pl_orbper'])
        if not p>0:continue
        old=next((r for r in y if r['pl_name']==t['pl_name']),{})
        ref.append(dict(tic=k,name=t['pl_name'],p=p,sigma=num(t['pl_orbpererr1'],0.),mass=max(num(t['pl_bmasse'],0.),num(old.get('pl_bmasse'),0.)),e=num(t['pl_orbeccen'],0.),e1=num(t['pl_orbeccenerr1'],0.),source='NEA',rot=num(t['st_rotp']),logL=num(t['st_lum'])))
    for k,entries in EXTRA.items():
        for name,p,sigma,mass,e in entries:ref.append(dict(tic=k,name=name,p=p,sigma=sigma,mass=mass,e=e,e1=0.,source='secondary',rot=np.nan,logL=np.nan))
    write(X/'orbits.csv',ref)
    return ref
def ranges(t,q,pmin,pmax,candidate_mass=10.,shift=0.,disputed=True):
    # Dimensionless radii in units of each companion semi-major axis. Circular new orbit.
    intervals=[(pmin,pmax)]
    for v in q:
        if not disputed and v['source']=='secondary':continue
        m=num(v['mass']);M=num(t['st_mass']);p=num(v['p']);e=np.clip(num(v['e'])+shift*num(v['e1']),0.,.95)
        if p>2.e5:continue
        k=np.sqrt(3.)*((candidate_mass+m)/(3*332946.*M))**(1./3.)
        left=p*(max(0.,1.-e-k)/(1.+k))**1.5
        right=p*((1.+e+k)/max(1.-k,1.e-8))**1.5
        new=[]
        for a,b in intervals:
            if min(b,left)>a:new.append((a,float(min(b,left))))
            if b>max(a,right):new.append((float(max(a,right)),b))
        intervals=new
    return intervals
def eligible():
    live()
    a=read(X/'comparison.csv.gz')
    ir={x['tic']:x for x in read('infr/observed.csv')}
    q=[]
    for t in a:
        if t['guard']and t['guard']!='new-infr/observed.csv':continue
        if t['guard']:
            v=ir.get(t['tic'])
            if not v or int(v['JWST_files'])or int(v['Spitzer_files']):continue
        if num(t['sy_tmag'])>=11.6 or t['local']!='True'or num(t['ruwe'])>1.5 or not num(t['st_mass'])>0 or not num(t['pin'])>0:continue
        if t['hostname']in ('Gl 725 B','DE CVn','G 196-3'):continue
        q.append(t)
    return q
def growth():
    live()
    q=prepare_priors();a=eligible();coverage=[];boundaries=[]
    for t in a:
        tic=int(t['tic']);orbs=[v for v in q if v['tic']==tic]
        lo,hi=num(t['pin']),min(120.,num(t['pout']))
        if not orbs or not lo<hi:continue
        lbol=num(orbs[0]['logL'])
        ratio=(10.**lbol/(num(t['st_rad'])**2*(num(t['st_teff'])/5772.)**4))**.75 if np.isfinite(lbol)else 1.
        def interval(tlo,thi,m,z,w=True):
            return ranges(t,orbs,tlo,thi,m,z,w)
        cand=interval(lo,hi,3.,0.,False)
        exact=interval(lo,hi,10.,0.)
        alt=interval(max(lo,lo*ratio),min(hi,num(t['pout'])*ratio),10.,1.)
        if max(lo,lo*ratio)>=min(hi,num(t['pout'])*ratio):alt=[]
        encode=lambda c:' '.join('%.5f-%.5f'%tuple(v)for v in c)
        periods=[num(v['period'])for v in read(X/'public_tces.csv')if int(v['tic'])==tic]
        b=dict(tic=tic,name=t['hostname'],n=int(t['n']),ratio=ratio,ntce=len(periods),tce_hz=sum(lo<p<hi for p in periods),lo=lo,hi=hi,three_me=encode(cand),ten_me=encode(exact),stress=encode(alt))
        boundaries.append(b)
        p=lo*(hi/lo)**((np.arange(192)+.5)/192.);phase=(np.arange(80)+.5)/80.
        h=.82*1.8149*num(t['st_rad'])*(p/num(t['st_mass']))**(1/3.)
        inside=lambda c:np.logical_or.reduce([(p>=x)&(p<=y)for x,y in c])if c else np.zeros(len(p),bool)
        ok=inside(exact);strict=inside(alt)
        sec=list(map(int,t['sectors'].split()));sigma=70+90.*10**(.245*(num(t['sy_tmag'])-8.))
        def count(ids):
            n=np.zeros((len(p),len(phase)))
            for s in ids:
                t0=(s-1)*27.31
                for x,y in ((.90,12.25),(14.25,25.9)):
                    n+=np.floor((t0+y)/p[:,None]-phase)-np.floor((t0+x)/p[:,None]-phase)
            return n
        for k in range(2,len(sec)):
            if len(sec)>12 and not .5<=k/len(sec)<=.78:continue
            D,S=sec[:k],sec[k:];d,f=count(D),count(S)
            template=(d>=3)&(f>=1)
            nmax=np.minimum(np.sqrt(d)/8.,np.sqrt(f)/5.)*np.sqrt(.85*h[:,None])/sigma
            nmax[(d<2)|(f<1)]=0.
            row=dict(tic=tic,name=t['hostname'],hrppm=sigma,train=' '.join(map(str,D)),test=' '.join(map(str,S)),nd=len(D),nt=len(S),stablefrac=ok.mean(),window=np.mean(template&ok[:,None]),window22=np.mean((d>=2)&(f>=2)&ok[:,None]),window21=np.mean((d>=2)&(f>=1)&ok[:,None]),stressfrac=strict.mean())
            for radius in [1.,1.6,2.35]:
                amp=.85*1.e6*(radius/109.076/num(t['st_rad']))**2*nmax
                group=ok[:,None]&(amp>=1.)&((d>=3)|((d==2)&(amp>=1.1)))
                hold=1.+.55*(f>=2)
                factor=.00465047*(num(t['st_rad'])+radius/109.076)/(num(t['st_mass'])*(p/365.25)**2)**(1/3.)
                weighted=factor[:,None]*group*hold*(.72+.28*strict[:,None])
                key=str(round(radius*100))
                row['detect'+key]=group.mean()
                row['bias'+key]=weighted.mean()
            row['score']=row['bias100']+row['bias160']+.25*row['bias235']
            coverage.append(row)
    write(X/'limits.csv',boundaries);write(X/'power.csv',coverage)
    for u in sorted(boundaries,key=lambda v:-max(x['score']for x in coverage if x['tic']==v['tic'])):
        r=max([x for x in coverage if x['tic']==u['tic']],key=lambda v:v['score'])
        print('%-14s'%r['name'],r['tic'],u['ten_me'],u['stress'],'TCE',u['ntce'],u['tce_hz'],r['nd'],r['nt'],'D3+T1',round(r['window'],3),'D2+T1',round(r['window21'],3),'p1.6',round(r['detect160'],3))
if __name__=='__main__':growth()
