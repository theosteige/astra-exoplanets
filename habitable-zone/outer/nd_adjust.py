"""Re-analyse authorized discovery products only. No network and no access to later exposures."""
from nd_bound import *
WIN='1a213be305e73a3160050d99c3216a169b47afc1d1de7b2b643b53cdb1c5b973'
DATA='1a8efe1053f4c05c8c77b91b6f875225b328488db6379ad9ecbc7360dd095952'
AMENDED=ND/'adapter.json';AD=ND/'adapter'
def diagnostics():
    auth(WIN,DATA)
    data=raw(DRAFT,DATA);obs=[]
    for (k,f),v in data.items():
        if f!='N':continue
        info=Counter((a['flagged'],a['rejected'],a['l2infobits'])for a in v)
        if any(num(a['ccfnoise'])!=0. for a in v)or min(num(a['dvrms'])for a in v)<=0.:raise ValueError('scope')
        obs.append(dict(star=k,n=len(v),n0=len(v),median_DVRMS_ms=1000.*np.median([num(a['dvrms'])for a in v]),clean2=info['0','0','2'],flag6=info['1','0','6'],reject3=info['0','1','3'],snr25=sum(num(a['extsnr'])>=25 for a in v)))
    if sum(x['clean2']for x in obs)!=130 or sum(x['n0']for x in obs)!=134:raise ValueError('flag set')
    return obs
def corrected(star,inst,tab,mode):
    records=[];bad=Counter()
    for v in tab:
        x=dict(v)
        if inst=='N':
            t=num(x['ccfjdsum']);tm=mjd(x['obsmjd'],x['exptime'])
            if not abs(t-tm)<.013:bad['timing']+=1;continue
            if not (num(x['flagged'])==0 and num(x['rejected'])==0):bad['flag']+=1;continue
            if num(x['l2infobits'])!=2:bad['unexpected-code']+=1;continue
            if mode=='strict'and num(x['extsnr'],0)<25.:bad['strict']+=1;continue
            y=num(x['ccfrvmod'if mode in ('alternate','dvrms')else'ccfrvsum'])*1000.
            err=1000.*num(x['dvrms'])
            x['diff']=1000.*(num(x['ccfrvmod'])-num(x['ccfrvsum']));n=int(num(x['obsmjd']))
        else:
            t=num(x['bjd']);n=int(t)-2400000
            if mode=='strict'and num(x['spec_flag'],0)>0:bad['strict']+=1;continue
            vkey='rv'if mode=='alternate'else'a_rv';y=num(x[vkey]);err=num(x['err_'+vkey])
        if not np.isfinite(t+y+err)or abs(y)>5.e5 or err<=0 or err>=50.:bad['nonphysical']+=1;continue
        records.append((n,t,y,max(.2,err),[num(x[k])for k in AUX[inst]]))
    groups=defaultdict(list)
    if records:
        # Robust cut about the secular trend. Barnard's star has large perspective acceleration.
        a=np.array([r[1]for r in records]);y=np.array([r[2]for r in records]);x=(a-np.median(a))/365.25
        slope=0.
        if np.ptp(x)>.4:
            from scipy.stats import theilslopes
            slope=theilslopes(y,x).slope
        res=y-slope*x;res-=np.median(res)
        reject=abs(res)>max(20.,6.*mad(res))
        for u,v in zip(records,reject):
            if v and mode!='untrimmed':bad['outlier']+=1;continue
            groups[u[0]].append(u)
    nights=[]
    for n,g in sorted(groups.items()):
        t,y,s=[np.array([x[i]for x in g])for i in [1,2,3]];w=s**-2;q=w/w.sum()
        if mode=='equal':q[:]=1./len(q)
        value=y@q
        e=np.sqrt(max(1./w.sum(),(y-value)**2@q*(q@q))+.40**2)
        act={k:np.nanmedian(v)if np.isfinite(v).any()else np.nan for k,v in zip(AUX[inst],np.array([x[4]for x in g]).T)}
        nights.append(dict(star=star,inst=inst,mode=mode,night=n,n=len(g),bjd=t@q,rv=value,err=e,**act))
    stats=dict(star=star,inst=inst,mode=mode,requested=len(tab),used=sum(x['n']for x in nights),nights=len(nights),formal='',scatter='',failures=json.dumps(dict(bad),sort_keys=True))
    if len(nights)<12:return None,stats,nights
    t,y,e=[np.array([r[k]for r in nights])for k in ['bjd','rv','err']]
    act={k:np.array([x[k]for x in nights])for k in AUX[inst]}
    stats.update(formal=np.median(e),scatter=mad(y-np.polyval(np.polyfit(t-np.mean(t),y,1),t-np.mean(t))))
    return Bag(star=star,inst=inst,t=t,y=y-np.median(y),e=e,act=act),stats,nights
def repair(data):
    sets=defaultdict(list);stats=[];catalog=[]
    flags=['primary','alternate','equal','untrimmed','dvrms','strict']
    for (star,inst),tab in data.items():
        cache={}
        for mode in flags:
            key='primary'if mode=='dvrms'and inst=='V'else mode
            if key not in cache:
                q,s,rows=corrected(star,inst,tab,key);stats.append(s);cache[key]=q
                if key=='primary':
                    cols=sorted(set(sum(AUX.values(),[])))
                    for r in rows:catalog.append({**{k:r[k]for k in 'star inst mode night n bjd rv err'.split()},**{k:r.get(k,'')for k in cols}})
            if cache[key]is not None:sets[star,mode].append(cache[key])
    return sets,stats,catalog
def tc_checks(sets):
    models=read(ND/'public/models.csv.gz')
    checks=[]
    for key,planet,tags in [(LA,'GJ 411 b',['HURT','ROSENTHAL','HARADA']),(NE,'GJ 3929 b',['BEARD']),(NE,'GJ 3929 c',['BEARD'])]:
        for tag in tags:
            sel=[r for r in models if r['pl_name']==planet and tag in r['pl_refname']]
            if len(sel)!=1:raise ValueError('control reference')
            v=sel[0];tc=num(v['pl_tranmid']);p=num(v['pl_orbper']);k0=PSTAR[key][1]if planet!='GJ 3929 b'else 1.77
            if not 2450000<tc<2461000:raise ValueError('conjunction')
            limbs=problem(sets,key,'control')
            if planet=='GJ 3929 b':
                # Leave out b, keep c as a nuisance basis and include low-frequency drift.
                def known_c_only(a):
                    z=a.s;t=z.t;b=nuisance(z,'control')
                    # Remove the two b columns. For GJ3929 there are only intercept and slope ahead of b.
                    if not np.allclose(b[:,2:4],template(t,KNOWN[NE][0])):raise ValueError('control basis')
                    b=np.c_[b[:,:2],template(t,KNOWN[NE][1]),b[:,4:]]
                    q=ortho(a.W@b);u=a.W@z.y
                    return Bag(s=z,t=t,n=len(t),W=a.W,q=q,z=u-q@(q.T@u))
                limbs=[known_c_only(u)for u in limbs]
            for inst in ['combined','N','V']:
                ls=[a for a in limbs if inst=='combined'or a.s.inst==inst]
                if not ls:continue
                sig=directed(ls,lambda t:-np.sin((2.*np.pi/p)*(t-tc)))
                rms=fit(ls,p)
                good=rms['Q']>=3.5 and sig['z']>=2. and .3*k0<sig['amp']<2.5*k0
                checks.append(dict(star=key,planet=planet,ref=tag,inst=inst,P=p,Tc=tc,Q=rms['Q'],K=rms['K'],reported=k0,expected=k0/sig['error'],**sig,passes=int(good and(inst!='combined'or len(ls)==2))))
    return checks
def controlled(tab):
    z={(x['planet'],x['ref'],x['inst']):x for x in tab}
    primary=[('GJ 3929 c','BEARD','combined')]+[('GJ 411 b',k,'combined')for k in ['HURT','ROSENTHAL','HARADA']]
    signs=[('GJ 3929 c','BEARD','N'),('GJ 3929 b','BEARD','combined'),('GJ 411 b','HURT','N')]
    return all(z.get(v,{}).get('passes',0)for v in primary)and all(z.get(v,{}).get('z',0)>0 for v in signs)
def revised(samples,n=NBOOT):
    # Preserve original periastron controls alongside the fixed epoch convention used by this diagnostic.
    with contextlib.redirect_stdout(io.StringIO()):result=pressure(scan(samples,n),samples,n)
    table=tc_checks(samples);result['published']=table
    passes=controlled(table)
    for label in ['','window_']:
        for x in result[label+'screen']:
            rows=[r for r in result[label+'calibration']if r['star']==x['star']]
            if not rows:continue
            for r in rows:r['adjusted']=min(1.,16.*r['raw_p'])
            x['max_p']=max(r['adjusted']for r in rows)
            flags=[f for f in x['failed'].split()if f not in ['null','controls']]
            if not passes:flags.append('controls')
            if x['max_p']>=.01:flags.append('null')
            x.update(failed=' '.join(flags),pass_all=int(len(flags)==0))
    return result
def verify_adapter(h):
    m=check(AMENDED,h)
    if m['release']!=DATA or m['window']!=WIN or m['family']!=16:raise ValueError('amendment')
    if m['quality']!=diagnostics():raise ValueError('quality')
    return m
def correction(h):
    verify_adapter(h);obs=raw(DRAFT,DATA);samples,stats,nightly=repair(obs)
    r=revised(samples);r['nightly']=nightly;r['quality']=stats
    return r
def location(k):return AD/filename(k).name
def report(h):
    d=correction(h)
    AD.mkdir(exist_ok=True)
    for k,a in d.items():
        if not a:continue
        p=location(k)
        if p.exists():
            if read(p)!=[{col:str(v)for col,v in x.items()}for x in a]:raise ValueError('replay '+k)
        else:write(p,a)
    for k in ['screen','window_screen']:
        for r in d[k]:print(k,r)
    print('PASS',sum(bool(x)for x in d.values()),len(d['published']),int(controlled(d['published'])))
if __name__=='__main__':
    def local(ev,args):
        if ev in ('socket.bind','socket.connect','socket.getaddrinfo','socket.sendto','socket.sendmsg'):raise RuntimeError('offline')
    sys.addaudithook(local)
    if sys.argv[1]=='verify':
        m=verify_adapter(sys.argv[2]);print('PASS',len(m['files']),len(m['quality']),m['family'])
    elif sys.argv[1]=='report':report(sys.argv[2])
    else:raise ValueError('mode')
