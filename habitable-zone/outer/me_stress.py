"""Discovery-only cross-reduction, shape and leave-one-night checks for every retained clock."""
from me_search import *
def models(tm,methods=('catalog','independent')):
    raw=get_raw(tm);out={}
    for method in methods:
        z=masked(tm,bundle(tm,method,False,raw))
        if len(z)<25:continue
        b=basis(light(z));cc=centers(b)
        if not len(cc):continue
        scales={}
        for h in DURS:
            r=values(b,b.origin+cc/BIN,h);a=r.good&(r.n>=2)
            scales[h]=max(1.,mad(r.z[a])if a.sum()>10 else 1.)
        out[method]=(b,scales)
    return out
def observations(model,ephem):
    b,scales=model;epoch,period,hour,sign=[float(ephem[k])for k in ('epoch','period','hour','sign')]
    scale=scales[hour];n1=int(math.ceil((b.t[0]-epoch-hour/24.)/period));n2=int(math.floor((b.t[-1]-epoch+hour/24.)/period));nn=np.arange(n1,n2+1);tt=epoch+nn*period
    q=values(b,tt,hour);i=np.flatnonzero(q.good);t=tt[i];u=q.u[i]
    if not len(i):return None
    l=np.searchsorted(b.t,t-hour/48.)-b.first[u];r=b.first[u]+b.N[u]-np.searchsorted(b.t,t+hour/48.)
    w=q.den[i]/scale**2;z=sign*q.z[i]/scale
    both=(l>=2)&(r>=2)&(q.n[i]>=2)
    return SimpleNamespace(nn=nn[i],t=t,w=w,z=z,dep=sign*q.dep[i],n=q.n[i],left=l,right=r,both=both,frac=q.info[i],scale=scale)
def evaluate(m,r):
    f=observations(m,r)
    if f is None:return None
    W=f.w.sum();N=f.dep*f.w;den=N.sum();dep=den/W;err=1./math.sqrt(W);z=dep/err
    power=f.w/W;dom=max(power)
    loo=np.min((den-N)/np.sqrt(np.maximum(W-f.w,1.e-15)))
    chi=np.sum(f.w*(f.dep-dep)**2)
    g=f.both
    zboth=N[g].sum()/np.sqrt(sum(f.w[g]))if np.any(g)else 0.
    g2=f.n>=2
    z2=N[g2].sum()/np.sqrt(sum(f.w[g2]))if np.any(g2)else 0.
    # Three unconstrained local excursions do not imply three independent planets.
    return dict(events=len(f.nn),e2=int(g2.sum()),n2=int(sum(f.z>=2.)),n3=int(sum(f.z>=3.)),both=int(sum(g)),both2=int(sum(g&(f.z>=2.))),bothz=zboth,z2=z2,dep=dep,err=err,z=z,loo=loo,chi=chi,dom=dom,rev=int(sum(f.z<=-3.)),maxz=max(f.z),npoint=int(f.n.sum()))
def metrics(tm):
    f=M/'peaks'/(tm+'.json.gz')
    if not f.exists():return []
    rows=json.loads(gzip.decompress(f.read_bytes()))['rows']
    if not rows:return []
    ms=models(tm);s=roster()[1][tm]
    if len(ms)<2:return []
    out=[]
    for r in rows:
        a=evaluate(ms['catalog'],r);b=evaluate(ms['independent'],r)
        if a is None or b is None:continue
        zs=min(a['z'],b['z']);zb=min(a['bothz'],b['bothz']);sl=min(a['loo'],b['loo'])
        rad=109.076*float(s['rad'])*math.sqrt(max(0.,a['dep']/1.e6))
        maxdev=max(a['chi']/max(1,a['events']-1),b['chi']/max(1,b['events']-1))
        # Broad descriptive admission. A passing row is eligible for inspection only.
        gate=(0.<rad<=2.50 and zs>=5.5 and sl>=3.65 and max(a['dom'],b['dom'])<=.64 and min(a['n2'],b['n2'])>=3 and max(a['rev'],b['rev'])==0 and maxdev<3.5 and min(a['both2'],b['both2'])>=1)
        common={k:r[k]for k in ['tm','tic','name','sign','epoch','period','hour','rank']}
        out.append(dict(**common,ntess=s['ntess'],ntce=s['ntce'],rad=rad,gate=int(gate),zs=zs,zb=zb,sl=sl,maxdev=maxdev,**{'c_'+k:v for k,v in a.items()},**{'r_'+k:v for k,v in b.items()}))
    return out
def run():
    allr=[]
    for i,tm in enumerate(order_stars()):
        f=M/'stress'/(tm+'.json.gz')
        if f.exists():a=json.loads(gzip.decompress(f.read_bytes()))
        elif not (M/'peaks'/(tm+'.json.gz')).exists():continue
        else:
            a=metrics(tm);put(f,gzip.compress((json.dumps(a,separators=(',',':'),allow_nan=False,default=lambda v:v.item())+'\n').encode(),mtime=0))
        allr+=a
    write('derived/stress.csv.gz',allr)
    clean=[v for v in allr if v['gate']]
    write('derived/admitted.csv',clean,cols=list(allr[0]))
    print('screen',len(allr),len(clean),Counter(v['sign']for v in clean),flush=True)
    for sign in (1,-1):
        seen=set()
        for v in sorted(clean,key=lambda x:-x['zs']):
            if v['sign']!=sign or v['tm']in seen:continue
            seen.add(v['tm'])
            print(sign,v['tic'],v['name'],round(v['period'],7),v['hour'],round(v['rad'],2),round(v['zs'],2),round(v['sl'],2),v['c_events'],v['c_n2'],v['c_both2'],round(v['zb'],2),v['ntess'],v['ntce'],flush=True)
            if len(seen)>=14:break
if __name__=='__main__':run()
