"""Read permissible rows only and preserve discovery flags, quality and opposite extraction tests."""
from nd_release import *
from types import SimpleNamespace as Bag
AUX={'N':'ccflines driftval extsnr airmass ccfnoise dvrms diff'.split(),'V':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split()}
def raw(code,second):
    cfg=allowed(code,second);out=defaultdict(list)
    for q in cfg['queries']:
        evidence(q,code,second)
        out[q['star'],'N']+=read(OBS/(q['key']+'.csv.gz'))
    n=json.loads((OBS/'dr1.json').read_bytes());f=OBS/'dr1.csv.gz'
    if n['allocation']!=code or n['release']!=second or n['output']!=dig(f):raise ValueError('DR1 receipt')
    a=read(f)
    if len(a)!=692 or any(list(r)!=V for r in a):raise ValueError('DR1 fields')
    for k in ACTIVE:
        sub=[r for r in a if r['object']==CAR[k]]
        if sorted(num(r['bjd'])for r in sub)!=cfg['DR1']['dates'][CAR[k]]:raise ValueError('discovery dates')
        out[k,'V']=sub
    return out
def mad(a):
    return 1.4826*np.median(np.abs(a-np.median(a)))
def reduce(star,inst,tab,mode):
    records=[];bad=Counter()
    for v in tab:
        x=dict(v)
        if inst=='N':
            t=num(x['ccfjdsum']);tm=mjd(x['obsmjd'],x['exptime'])
            if not abs(t-tm)<.013:bad['timing']+=1;continue
            if not (num(x['flagged'])==0 and num(x['rejected'])==0):bad['flag']+=1;continue
            if mode=='strict'and (num(x['l2infobits'])!=0 or num(x['extsnr'],0)<25.):bad['strict']+=1;continue
            y=num(x['ccfrvsum'if mode=='alternate'else'ccfrvmod'])*1000.
            err=1000.*num(x['dvrms'if mode=='dvrms'else'ccfnoise'])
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
def reduced(data):
    sets=defaultdict(list);stats=[];catalog=[]
    flags=['primary','alternate','equal','untrimmed','dvrms','strict']
    for (star,inst),tab in data.items():
        cache={}
        for mode in flags:
            key='primary'if mode=='dvrms'and inst=='V'else mode
            if key not in cache:
                q,s,rows=reduce(star,inst,tab,key);stats.append(s);cache[key]=q
                if key=='primary':
                    cols=sorted(set(sum(AUX.values(),[])))
                    for r in rows:catalog.append({**{k:r[k]for k in 'star inst mode night n bjd rv err'.split()},**{k:r.get(k,'')for k in cols}})
            if cache[key]is not None:sets[star,mode].append(cache[key])
    return sets,stats,catalog
