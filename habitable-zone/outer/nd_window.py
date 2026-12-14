"""Pre-science addition. Test internal-only coincidences using actual spectral windows."""
from nd_scan import *
from nd_power import nuisance as timing_nuisance
from functools import lru_cache
TOTAL=8
@lru_cache(None)
def reserve(star):
    groups=defaultdict(list)
    for x in read(CAL):
        if x['role']=='R'and x['star']==star:groups[x['night']].append(num(x['jd']))
    times=np.array(sorted([np.mean(v)for v in groups.values()]))
    if len(times)!={BA:68,LA:70}[star]:raise ValueError('reserve dates')
    B=ortho(timing_nuisance(times,star,'N',False))
    return times,B
def alt_periods(a):
    z=[x for x in a if x['block']]
    if not z or any(x['tag']!='past'or (x['h']==1. and x['daily']==0. and x['yearly']==0)for x in z):return []
    return sorted(set(x['P0']for x in z))
def design(star,g,p):
    t,u=reserve(star);r=template(t,p)
    return np.vstack([project(a,template(a.t,p))for a in g.ls]),r-u@(u.T@r)
def measure(star,g,p,sources):
    d,t=design(star,g,p);ud,ut=ortho(d),ortho(t)
    def rho(a,b):return float(np.linalg.svd(a.T@b,compute_uv=False)[0])
    result=[]
    for source in sources:
        x,y=design(star,g,source);x2,y2=design(star,g,source*.5)
        b0,b1=ortho(x),ortho(y);c0,c1=ortho(np.c_[x,x2]),ortho(np.c_[y,y2])
        rD,rT=rho(ud,b0),rho(ut,b1)
        rhD,rhT=rho(ud,c0),rho(ut,c1)
        window=np.abs(np.mean(np.exp((2j*np.pi*(1./p-1./source))*(g.t-EPOCH))))
        rtime=reserve(star)[0]
        windowR=np.abs(np.mean(np.exp((2j*np.pi*(1./p-1./source))*(rtime-EPOCH))))
        clear=rD<.75 and rT<.80 and rhD<.85 and rhT<.85
        result.append(dict(star=star,period=p,source=source,window_D=window,window_T=windowR,rD=rD,rT=rT,rhD=rhD,rhT=rhT,clear=int(clear)))
    return result
def compared(star,g,q,sources,noise):
    d,t=design(star,g,q['P']);phase=unit(q);x=d@phase;z=t@phase
    rows=[]
    for p in sources:
        rivals=[]
        for f in 1./p+np.linspace(-.85,.85,17)/g.span:
            a,b=design(star,g,1./f);a2,b2=design(star,g,.5/f)
            u=np.c_[a,a2];v=np.c_[b,b2]
            e=np.linalg.lstsq(u,g.y,rcond=1.e-10)[0]
            hd=ortho(u);ht=ortho(v);xd=x-hd@(hd.T@x);zt=z-ht@(ht.T@z)
            strength=np.linalg.norm(u@e)
            signed=xd@g.y/max(1.e-10,np.linalg.norm(xd))
            expected=np.linalg.norm(zt)*q['K']/2.5
            rivals.append(dict(star=star,noise=noise,period=q['P'],reference=p,competing=1./f,Q=strength,dQ2=q['Q']**2-strength**2,z_unique=signed,signed_flip=-signed,test_unique=expected,forecast_gap=np.linalg.norm(q['K']*z-v@e)/2.5,s1=e[0],c1=e[1],s2=e[2],c2=e[3]))
        rows.extend(rivals)
    return rows
def separate(star,g,tops,noise):
    rows=[];pick=None;match=None
    for v in tops:
        al=aliases(star,g,v);reference=alt_periods(al)
        if not reference:continue
        tests=measure(star,g,v['P'],reference)
        rows.extend(dict(noise=noise,rank=v['rank'],**r)for r in tests)
        if pick is None and all(x['clear']for x in tests):pick,match=v,reference
    return rows,pick,match
def adjusted(stats):
    for c in stats:c['adjusted']=min(1.,TOTAL*c['raw_p'])
    return max(r['adjusted']for r in stats)
def pressure(result,sets,n=NBOOT):
    # Keep the old stricter rules except for increasing the correction on every probability.
    for r in result['screen']:
        rows=[q for q in result['calibration']if q['star']==r['star']]
        if not rows:continue
        pp=adjusted(rows);r['max_p']=pp
        if pp>=.01 and 'null'not in r['failed'].split():
            r['pass_all']=0;r['failed']=(r['failed']+' null').strip()
    for k in STARS:
        ls=problem(sets,k);prior=next(q for q in result['screen']if q['star']==k)
        summary=dict(star=k,period='',mass='',Q=0.,P_red='',Q_red=0.,max_p='',pass_all=0,failed='no additional eligible clock')
        result['window_screen'].append(summary)
        if len(ls)!=2:summary['failed']='missing data';continue
        g=grid(k,ls);gr=grid(k,problem(sets,k,'red'));selected={}
        for model,h in [('base',g),('red',gr)]:
            tops=[v for v in result['peaks']if v['star']==k and v['noise']==model]
            a,pick,refs=separate(k,h,tops,model)
            result['windows']+=a
            if pick:selected[model]=(pick,refs)
        if 'base'not in selected:continue
        q,sources=selected['base']
        # All blockers for this orbit were internal aliases. Compare against every rival even for a weak peak.
        alt=compared(k,g,q,sources,'base')
        b=selected.get('red',(None,[]))[0]
        if b:alt+=compared(k,gr,b,sorted(set(sources+selected['red'][1])),'red')
        result['rivals']+=alt
        evidence=[calibrate(gr if kind=='correlated'else g,k,kind,(b['gridQ']if b else 0.)if kind=='correlated'else q['gridQ'],n)for kind in ['gaussian','permutation','week','month','rotation','correlated']]
        pp=adjusted(evidence);result['window_calibration']+=evidence
        st=stress(sets,k,g,q);di=diagnostic(g,q);tr=transfer(g,q);lo=leaveout(g,q)
        for key,v in [('stress',st),('activity',di),('transfer',tr),('leaveout',lo),('aliases',aliases(k,g,q))]:result['window_'+key]+=v
        gates=dict(full='full'not in prior['failed'].split(),controls='controls'not in prior['failed'].split(),
            interior=min(g.p)<q['P']<max(g.p),mass=0.<q['M']<=10.,Q=q['Q']>=6.,null=pp<.01,
            red=bool(b and b['Q']>=5. and abs(1./b['P']-1./q['P'])*g.span<=.75),
            distinct=min(a['dQ2']for a in alt)>=12 and min(a['z_unique']for a in alt)>=4. and min(a['test_unique']for a in alt)>=3. and min(a['forecast_gap']for a in alt)>=4.,
            activity=len(di)>=5 and not any(x['Q']>=4. for x in di),
            stress=min(x['z']for x in st)>=3.,transfer=len(tr)>=4 and all(x['z']>0. for x in tr),
            leave=bool(lo)and min(x['z']for x in lo)>=4.)
        summary.update(period=q['P'],mass=q['M'],Q=q['Q'],P_red=b['P']if b else'',Q_red=b['Q']if b else 0.,max_p=pp,pass_all=int(all(gates.values())),failed=' '.join(t for t,y in gates.items()if not y))
    return result
