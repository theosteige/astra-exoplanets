"""Audit all two-event cycle aliases, using discovery TGLC only.

The sparse kernel keeps one representative per ordered event pair and
multiplicity class. A tie in two observed epochs does not identify P.
The aperture and PSF extractions share photons. These are ranking scores.
"""
from concurrent.futures import ProcessPoolExecutor
import time,sys,math
import numpy as np,pandas as pd
import frontier_coherent as fc
from frontier_coherent import fd,fr
from mixed_review import spec,events
import tess_stars2px as tp

D=fc.C/'pairs'
def pool(stage):
    paths=list(fc.C.glob(f'stage{int(stage)}_k110_0_*[0-9].csv.gz'))
    assert len(paths)==1
    w=pd.read_csv(paths[0])
    a=w[w.kind=='two'].copy()
    assert (a.nev==2).all() and (a.k.round()==a.k).all()
    a['last']=a['T']+a.k*a.P
    a['min2']=np.minimum(a['drop'],a.minz)
    a=a[(a.order<=0)|((a.z>=5.7)&(a.min2>=2.75)&(a.rp<=3.75)&(a.chi<9))].copy()
    return a

def anchors(parts,r):
    # Use both events in isolation, even for the shorter, ambiguous periods.
    gap=r['last']-r['T']
    d=1.10*r['D']
    v=events(parts,gap,r['T'],d)
    out={k:np.array([[a['dep']*r['sign'],a['err'],a['z']*r['sign'],a['wrms'],a['n'],
            a['cov'],a['peak'],a['med']*r['sign'],a['sec']]for a in v
            if a['series']==k and a['cycle']in (0,1)])for k in 'pqs'}
    if any(len(out[k])!=2 for k in 'ps'):return {}
    res={}
    for k,a in out.items():
        if len(a)!=2:continue
        h=1./a[:,1]**2
        dep=a[:,0]@h/h.sum()
        res.update({k+'_'+q:s for q,s in dict(z=dep*np.sqrt(h.sum()),dep=dep,err=1./np.sqrt(h.sum()),
            weak=np.min(a[:,2]),strong=np.max(a[:,2]),rms=np.max(a[:,3]),n=np.min(a[:,4]),
            cov=np.min(a[:,5]),peak=np.max(a[:,6]),med=np.min(a[:,7]/a[:,1]),
            dif=abs(np.diff(a[:,0])[0])/np.linalg.norm(a[:,1]),s0=a[0,8],s1=a[1,8]).items()})
    return res

def aliases(r,t,parts,late):
    # Inclusive physical range for this star, no duration-derived period cut.
    dt=r['last']-r['T']
    low=int(np.ceil(dt/t['hzmax']-1.e-9));high=int(np.floor(dt/t['hzmin']+1.e-9))
    assert low<=r['k']<=high
    opts=[]
    sg=r['sign']
    for m in range(max(1,low),high+1):
        p=dt/m
        tc=r['T'];d=r['D']*1.10
        # Ignored cadences do not turn into exclusions. A third event is a
        # diagnostic and a separate multi-event candidate if actually present.
        local=[a for a in events(parts,p,tc,d,quad=False) if a['cycle']not in (0,m)]
        st={}
        for k in 'ps':
            x=[a for a in local if a['series']==k]
            h=np.array([1./a['err']**2 for a in x])
            dep=np.array([sg*a['dep']for a in x])
            reference=r[k+'_dep'];var=r[k+'_err']**2
            # Common uncertainty in both anchors is propagated once.
            u=h.sum();v=(h@dep)
            pr=h@(dep-reference)
            de=.5*(2*v*reference-u*reference**2+
                    var*pr**2/(1.+u*var)-np.log1p(u*var))
            st[k+'_other']=len(x)
            st[k+'_zz']=v/np.sqrt(max(u,1.e-20))
            st[k+'_check']=de
        j=np.arange(np.ceil((late.min()-14.-tc)/p),np.floor((late.max()+14.-tc)/p)+1,dtype=int) if len(late)else np.empty(0,int)
        gaps=np.abs((tc+j*p)[:,None]-late)
        ns=int((gaps<12.1).any(axis=1).sum())
        nclose=int((gaps<14.0).any(axis=1).sum())
        opts.append(dict(order=r['order'],sign=sg,rank=r['rank'],T=tc,period=p,
            k=m,aliases=high-low+1,chosen=m==r['k'],**st,
            flux=t['lum']/(t['mass']**(2/3)*(p/365.256)**(4/3)),
            dr=d*24/t['td']/(p/t['prg'])**(1/3),
            predicted=ns,possible=nclose))
    return opts

def work(arg):
    r,obs,x,late=arg;obs=tuple(fd.SimpleNamespace(**q)for q in obs)
    data=fr.data_for(r['source_id'],{r['source_id']:obs})
    assert all(h['SECTOR']<=55 for h,*_ in data)
    parts=spec(data);o=[];z=[]
    for w in x:
        y=anchors(parts,w)
        if not y:continue
        w.update(y)
        w['rad']=r['rad']
        w['r_fit']=109.076*r['rad']*np.sqrt(max(0.,.5*(y['p_dep']+y['s_dep']))*1.e-6)
        w['weak']=min(y['p_weak'],y['s_weak'])
        w['both']=min(y['p_z'],y['s_z'])
        w['diff']=abs(y['p_dep']-y['s_dep'])/np.hypot(y['p_err'],y['s_err'])
        w['merit']=(.27*w['z']+.29*w['both']+.27*np.sqrt(2.)*w['weak']+.17*y.get('q_z',0.)
            -.55*max(0.,w['diff']-1.,y['p_dif']-1.45,y['s_dif']-1.45)
            -.55*max(0.,y['p_rms']-1.48,y['s_rms']-1.48)
            -.65*max(0.,w['r_fit']-2.55)-.4*(min(y['p_n'],y['s_n'])<3)
            -.3*(min(y['p_med'],y['s_med'])<1.)-.4*(y['p_s0']==y['p_s1']))
        o.append(w)
        if r['order']<=0 or (w['merit']>=4.72 and w['weak']>2.05 and w['both']>=4.55
                 and min(y['p_cov'],y['s_cov'])>.65 and w['r_fit']<3.30):
            z.extend(aliases(w,r,parts,late))
    return o,z

def run(stages,n):
    table,obs,_=fd.verify()
    z=table.set_index('order',drop=False).to_dict('index')
    v=pd.read_csv(fd.S/'sectors.csv.gz')
    sc=tp.TESS_Spacecraft_Pointing_Data()
    mids=dict(zip(sc.sectors,sc.midtimes-2457000.))
    late={i:d.sec.map(mids).to_numpy()for i,d in v[v.sec.between(56,110)].groupby('order')}
    assert all(np.isfinite(m).all()for m in late.values())
    D.mkdir(exist_ok=True)
    with ProcessPoolExecutor(n)as ex:
        for stage in stages:
            a=pool(stage);rows=[];scored=[];start=time.monotonic()
            print('selected',stage,len(a),a.order.nunique(),flush=True)
            inp=((z[i],[q._asdict()for q in obs[z[i]['source_id']]],g.to_dict('records'),late.get(i,np.empty(0)))
                   for i,g in a.groupby('order',sort=False))
            for i,(x,r)in enumerate(ex.map(work,inp,chunksize=5)):
                rows.extend(x);scored.extend(r)
                if (i+1)%400==0:print(i+1,len(rows),len(scored),round(time.monotonic()-start,2),flush=True)
            fc.save(D/f'anchors{stage}.csv.gz',pd.DataFrame(rows))
            fc.save(D/f'aliases{stage}.csv.gz',pd.DataFrame(scored))
if __name__=='__main__':
    assert __debug__
    run([int(a) for a in sys.argv[1:]],2)

