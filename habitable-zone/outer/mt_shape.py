"""Discovery-only local profile stress tests. Use the same signs for flares."""
from mt_alias import *
from me_filter import combine
from functools import lru_cache
def get_banks(t):
    out=build(t)
    for b in out.values():
        b.py=np.diff(b.p.sy);b.sy=np.diff(b.s.sy)/b.crowd
    return out
def project(x,q,y,floor,quad=False):
    X=np.column_stack([np.ones_like(x),x,x*x,q])if quad else np.column_stack([np.ones_like(x),x,q])
    w=np.ones(len(x));g=q<.05
    for step in range(4):
        mat=X.T@(w[:,None]*X)
        try:C=np.linalg.inv(mat)
        except np.linalg.LinAlgError:return None
        beta=C@(X.T@(w*y));r=y-X@beta
        sig=max(floor,mad(r[g]));w=np.minimum(1.,(2.65*sig/np.maximum(abs(r),1.e-12))**2)
    if C[-1,-1]<=0.:return None
    dep=-beta[-1];err=sig*np.sqrt(C[-1,-1])
    fit=y-X[:,:-1]@beta[:-1]
    return SimpleNamespace(d=dep,w=err**-2,z=dep/err,sig=sig,flat=fit)
def one(b,tc,h,sign):
    width=.87*h/24.;ww=width*720.
    i,j=np.searchsorted(b.tc,[tc-3.1*width,tc+3.1*width])
    if j-i<2.2*ww:return None
    x=(b.tc[i:j]-tc)/width
    ins=abs(x)<.5;L=(x<-.65)&(x>-2.5);R=(x>.65)&(x<2.5)
    if sum(ins)<.65*ww or min(sum(L),sum(R))<.68*ww:return None
    q=np.clip(.5+(.5-abs(x))/math.hypot(.155,1./ww),0.,1.)
    p=b.py[i:j]*sign;s=b.sy[i:j]*sign
    loc=abs(x)<1.85
    a=project(x[loc],q[loc],p[loc],b.p.sigma)
    d=project(x,q,p,b.p.sigma,True);e=project(x,q,s,b.s.sigma/b.crowd,True)
    if a is None or d is None or e is None:return None
    f=d.flat/d.sig;side=(abs(x)>.62)&(abs(x)<2.55);cen=abs(x)<=.46
    early=cen&(x<0.);late=cen&(x>=0.)
    if not early.any()or not late.any():return None
    # Localized negative excursions must persist under both sidebands and
    # cannot simply be the shoulder of a brighter event in one baseline.
    rev=max(0.,float(np.quantile(f[side],.985)))
    near=abs(x)>.6
    left=np.median(f[near&(x<0.)]);right=np.median(f[near&(x>0.)])
    inner=np.median(f[cen])
    diff=(min(left,right)-inner)*math.sqrt(sum(cen))
    orient=min(-np.mean(f[early]),-np.mean(f[late]))*math.sqrt(sum(cen))
    tag=dict(bjd=tc,sector=b.sector,ninside=int(sum(ins)),opposite=rev,contrast=diff,halves=orient)
    for mode,v in [('a',a),('p',d),('s',e)]:
        tag.update({mode+'_d':v.d,mode+'_w':v.w,mode+'_z':v.z})
    return tag
def sample(bank,r):
    t,p,h,sign=[float(r[k])for k in ('epoch','period','hour','sign')];visits=[]
    for b in bank.values():
        lo=int(math.ceil((b.tc[0]-t)/p));hi=int(math.floor((b.tc[-1]-t)/p))
        for k in range(lo,hi+1):
            v=one(b,t+p*k,h,sign)
            if v is not None:visits.append(dict(cycle=k,**v))
    return visits
def examine(bank,r):
    visits=sample(bank,r)
    if len(visits)<2:return None,[]
    ms=[combine(visits,m)for m in ('a','p','s')]
    z=min(m['z']for m in ms);loo=min(m['loo']for m in ms)
    chi=max(m['chi']for m in ms);dom=max(m['dominance']for m in ms)
    p=ms[1]
    # A sideband with a large excess invalidates that individual epoch for
    # this sensitivity analysis. We still retain every nominal observation.
    clean=[v for v in visits if v['opposite']<=4.0]
    m=combine(clean)
    zc=m['z'];n2=sum(v['p_z']>=1.85 and v['halves']>.35 and v['contrast']>.65 for v in clean)
    fc=sum(v['p_z']>2. and v['contrast']>1.35 and v['halves']>.75 for v in clean)
    strong=sum(v['p_z']>3. and v['contrast']>2. and v['halves']>1.5 for v in clean)
    wide=len(visits)>=3
    gate=bool(z>=4.9 and zc>=5.25 and loo>=2.8 and dom<=.75 and chi<=3.8 and n2>=2 and (wide and fc>=1 or strong>=2) and p['worst']>-3.5)
    score=.38*z+.27*zc+.35*loo-.25*max(0.,chi-1.)+.12*min(fc,5)
    common={k:r[k]for k in ('tic','field','seed','sign','epoch','period','hour','alias','rproxy','score','zmin','loomin')}
    return dict(**common,keep=int(gate),rank=score,shape_z=z,shape_loo=loo,shape_chi=chi,shape_dom=dom,clear_z=zc,clear_n=len(clean),n2=n2,balanced=fc,strong=strong,pz=p['z'],sz=ms[2]['z'],az=ms[0]['z'],depth=p['depth'],error=p['err'],odd_z=p['odd_z'],n=len(visits)),visits
def run():
    inp=readcsv(MT/'alias.csv.gz');rows=[];vis=[];group=defaultdict(list)
    for x in inp:
        if x['quality']!='1':continue
        if x['tic']=='92226327'and (abs(float(x['period'])-24.73723)>.0004 or x['sign']!='1'):continue
        group[x['tic']].append(x)
    for t,g in group.items():
        bank=get_banks(t)
        for x in g:
            r,e=examine(bank,x)
            if r is None:continue
            k=f"MS{len(rows)+1:05d}";rows.append(dict(which=k,**r))
            vis.extend([dict(which=k,**v)for v in e])
        print(t,len(g),len(rows),flush=True)
    rows.sort(key=lambda x:-x['rank'])
    dump('shapes.csv.gz',rows);dump('shape_events.csv.gz',vis)
    print('all',len(rows),Counter(v['sign']for v in rows if v['keep']and v['tic']not in CAL),flush=True)
    for s in ['1','-1']:
        seen=set()
        for v in rows:
            if not v['keep']or v['sign']!=s or v['tic']in seen:continue
            seen.add(v['tic']);print(v['which'],v['tic'],s,round(float(v['period']),6),v['n'],round(v['shape_z'],2),round(v['shape_loo'],2),v['balanced'],round(float(v['rproxy']),2),flush=True)
        print('hosts',len(seen),flush=True)
if __name__=='__main__':run()
