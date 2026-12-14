"""Reproduction receipts, sensitivity estimates and exploratory alternatives using only D."""
from nr_search import *
def audit(rows,idx):
    ok,decisions,summary=extract_all(rows,idx);ret=[]
    for i,r in enumerate(rows):
        key=r['uid'];z=idx[key];d=r.get('data',{});flag=decisions[i]
        if z['arm']!='D'or z['role']!='consider'or z['archive']!='ESO'or z['reason']:raise ValueError('domain')
        if not r['attempts']:raise ValueError('no retrieval receipt')
        if 'data'in r and d['ARCFILE']!=key+'.fits':raise ValueError('wrong header')
        if 'data'in r and ('S1D_FINAL_TRUNCATED'in d['ORIGFILE']or d['MJD-OBS']>=60676.):raise ValueError('era')
        if 'data'in r and not re.fullmatch('[0-9a-f]{64}',r['attempts'][-1]['sha256']):raise ValueError('missing digest')
        ret.append(dict(order=i,star=z['star'],uid=key,inst=r['era'],block=z['block'],night=r['night'],nread=sum(a.get('n',0)for a in r['attempts']),
                header=r.get('header_size',''),header_sha=r.get('header_sha',''),outcome=flag['outcome'],bjd_s=flag['bjd_s'],utc_s=flag['utc_s'],
                qc=d.get('ESO QC SCIRED CHECK',''),snr=d.get('SNR',''),mask=d.get('ESO QC CCF MASK','')))
    if [z['uid']for z in ret]!=raw(ALLOC)['order']:raise ValueError('chronology')
    return ret,ok
def proximity(s,top):
    info=next(q for q in selected()if q['target_name']==s.star);ids=set(info['all_tics'].split())
    periods0=[('lunar',29.53059),('lunar_sidereal',27.32166),('year',YREL),('day',1.),('sidereal',.9972696)]
    periods0+=[('TCE_'+r['period'],num(r['period']))for r in read(N/'public/tces.csv')if r['tic']in ids]
    if s.star in ROT:periods0.append(('rotation',ROT[s.star]))
    if s.star=='GJ9066':
        periods0 += [('giant',771.36),('Gaia',764.05),('old',241.88),('oldrot',1.932),('oldA',11.54),('oldB',15.44),('oldC',14.59)]
    for kind,per in periods0:
        if per<=0. or not np.isfinite(per):continue
        delta,trial,m,n,h=min((abs(1./top-f)*np.ptp(s.t),1./f,m,n,h)
           for m in range(-2,3)for n in range(-2,3)for h in (.5,1.,2.,3.,4.)
           if (f:=abs(h/per+m/YREL+n/.9972696))>1.e-9)
        yield dict(star=s.star,P=top,source=kind,original=per,nearest=trial,cycles=delta,annual=m,sidereal=n,harmonic=h)
def broad(a):
    span=np.ptp(a.t);n=int(np.ceil(span*(2.2-1./1000.)*12.))
    freq=np.linspace(1./1000.,2.2,n+1)
    val=[];K0=[]
    for v in np.array_split(freq,1+len(freq)//768):
        g=grid(a,1./v);val.extend(g.fraction);K0.extend(g.amp)
    ok=np.isfinite(val);z=np.asarray(val)
    for rank in range(1,13):
        if not ok.any():break
        i=np.argmax(np.where(ok,z,-np.inf));u=1./freq[i]
        ok &= abs(freq-freq[i])>.95/span
        yield dict(star=a.s.star,rank=rank,nfreq=len(freq),P=u,frac=z[i],K=K0[i],HZ=int(a.s.params['inner']<=u<=a.s.params['outer']))
def information(a,p):
    q=project(a,signal(a.t,p));v=np.linalg.svd(q,compute_uv=False)
    return K(1.,p,a.s.params['mass'])*np.array([np.linalg.norm(v)/np.sqrt(2.),min(v)])
def sensitivity(a):
    period=np.geomspace(a.s.params['inner'],a.s.params['outer'],101)
    avg,weak=np.median(np.vstack([information(a,p)for p in period]),axis=0)
    inp=read(N/'injections.csv.gz')
    for mass in (3.,10.):
        u=[z for z in inp if z['star']==a.s.star and num(z['mass'])==mass];assert len(u)==36
        ok=[r for r in u if int(r['within_half_resolution'])]
        yield dict(star=a.s.star,mass=mass,n=len(u),conditional_rms=avg*mass,conditional_low=weak*mass,returned=len(ok),
                    pos=sum(num(z['orientation'])>0 for z in ok),neg=sum(num(z['orientation'])<0 for z in ok),
                    returned_z5=sum(num(z['Z'])>=5. for z in ok))
def run():
    rows,idx=load();log,obs=audit(rows,idx);write(N/'acquisition.csv.gz',log)
    out=defaultdict(list);print('Headers',len(log),'byte count',sum(z['nread']for z in log),Counter((z['inst'],z['outcome'])for z in log))
    for name in LIST:
        s,_=make(obs,name)
        if s is None or len(set(s.night))<15:continue
        a=build(s);x=a.r*a.L
        for inst in np.unique(s.inst):
            m=s.inst==inst
            out['precision'].append(dict(star=name,inst=inst,starscope=len(set(s.night)),measurements=int(sum(m)),multi=int(sum(s.nexp[m]>1)),
                    dof=a.dof,median_err=np.median(s.err[m]),fitted=np.median(a.L[m]),jitter=a.reml[inst],residual_mad=scatter(x[m]),weighted_scale=a.scale))
        if name not in LIST[:3]:continue
        out['recovery']+=list(sensitivity(a));out['expanded']+=list(broad(a))
        p=periods(s);q=grid(a,p)
        for k,j in enumerate(split_periods(p,q,s.t,count=3)):
            u=p[j];t=np.sort((s.t/u)%1.)
            for z in proximity(s,u):out['aliases'].append(dict(rank=k+1,**z))
            info=information(a,u)
            out['sampling'].append(dict(star=name,rank=k+1,P=u,gap=max(np.diff(np.r_[t,t[0]+1.])),conservative=int(s.params['conservative']<=u<=s.params['maximum']),
                  conditional_z3=3.*info[0],worst_z3=3.*info[1],conditional_z10=10.*info[0],worst_z10=10.*info[1]))
    for k,v in out.items():
        if v:write(N/(k+'.csv.gz'),v)
    for z in out['recovery']:print(z['star'],z['mass'],np.round(z['conditional_rms'],2),z['returned'],z['returned_z5'])
if __name__=='__main__':run()
