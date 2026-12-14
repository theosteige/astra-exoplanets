"""Verify discovery receipts and aggregate all usable sub-exposures with nightly uncertainty floors."""
from yr_release import *
from types import SimpleNamespace as Bag
C='Gl436'
AUX={'SP':'BERV AIRMASS RV_DRIFT WFPDRIFT CCFMFWHM CCFMCONT CCFMBISV TLPEH2O SPEMSNR CCFSNRST'.split(),
     'VIS':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split(),'HN':[]}
def raw(q,rows,code,second):
    for f in ['hn','dr1']:
        record=json.loads((OBS/(f+'.json')).read_bytes())
        if record['allocation']!=code or record['release']!=second:raise ValueError('release')
        target=OBS/('hn.csv'if f=='hn'else'dr1.csv.gz')
        if record['output']!=dig(target):raise ValueError('optical hash')
    meta=json.loads((OBS/'receipt.json').read_bytes());blob=OBS/'headers.jsonl.gz'
    if meta['packed']!=dig(blob)or meta['allocation']!=code or meta['release']!=second:raise ValueError('headers')
    b=gzip.decompress(blob.read_bytes())
    if sha(b)!=meta['raw']or b'/minoc/'in b or b'~'in b:raise ValueError('identity')
    ctrl=json.loads((CTRL/'receipt.json').read_bytes());data=gzip.decompress((CTRL/'headers.jsonl.gz').read_bytes())
    if sha(data)!=ctrl['digest']:raise ValueError('old control identity')
    ad={a['key']:a for a in rows};cd={a['key']:a for a in read('joint1151/potential.csv')if a['key']in set(q['control'])}
    obs=defaultdict(list)
    for name,part,idx in [(S,b,ad),(C,data,cd)]:
        seen=set()
        for x in map(json.loads,part.splitlines()):
            key=x['key']
            if name==C and key not in cd:continue
            if key in seen or key not in idx or x['uri']!=idx[key]['uri']or x['star']!=idx[key]['star']or int(x['night'])!=int(idx[key]['night']):raise ValueError('header ID')
            if name==S:
                if x['release']!=second:raise ValueError('route')
                for r in x['routes']:
                    if r['key']!=x['uri']or not sp.identical(x['uri'],'https://'+r['origin']+'/'+x['uri']):raise ValueError('route')
            if 'data'in x:
                if set(x['data'])!=set(KEYS):raise ValueError('fields')
                note=x['attempts'][-1]
                if not(note['status']in (200,206)and x['header_end']<=note['n']<=note['limit']<=288000 and len(note['sha256'])==64):raise ValueError('header limit')
            obs[name,'SP'].append((x,idx[key]));seen.add(key)
        if seen!=set(idx):raise ValueError('coverage')
    dr=read(OBS/'dr1.csv.gz');hn=read(OBS/'hn.csv')
    for star in ACTIVE:
        sub=[v for v in dr if v['object']==CAR[star]]
        if sorted(num(v['bjd'])for v in sub)!=q['DR1']['dates'][CAR[star]]:raise ValueError('DR1')
        obs[star,'VIS']=sub
    if len(dr)!=286 or any(list(v)!=DR_COLS for v in dr):raise ValueError('DR1 labels')
    match(q['HN'],hn,q['HN']['science']);obs[G,'HN']=hn
    return obs
def mad(a):return 1.4826*np.median(abs(np.asarray(a)-np.median(a)))
def reduce(star,inst,tab,mode):
    records=[];bad=Counter()
    def clean(x):return re.sub('[^A-Z0-9]','',str(x).upper())
    for v in tab:
        if inst=='SP':
            h,row=v
            if 'data'not in h:bad['network']+=1;continue
            x=h['data'];names={'GL436','GJ436'}if star==C else{'GL406','GJ406','WOLF359','CNLEO','J10564070','LHS36'}
            if x['VERSION']!='0.7.295'or x['DPRTYPE']not in ('POLAR_FP','OBJ_FP'):bad['version']+=1;continue
            if any(clean(x[k])not in names for k in ['OBJECT','DRSOBJN']):bad['identity']+=1;continue
            mid=.5*(num(row['mjd'])+num(row['end']));t=num(x['BJD']);n=int(row['night'])
            if not abs(num(x['MJDMID'])-mid)<.0035 or not abs(t-2400000.5-mid)<.012:bad['timing']+=1;continue
            y=num(x['MKT_ARV']);err=num(x['MKT_AERV']);drift=1000.*num(x['RV_DRIFT'])
            if mode=='ccf':y=num(x['RV_CORR'])*1000.
            elif mode!='alternate':y+=(-1. if mode=='minus'else 1.)*drift
        else:
            x=v
            if inst=='VIS':
                t=num(x['bjd']);r='rv'if mode=='alternate'else'a_rv';y=num(x[r]);err=num(x['err_'+r])
            else:t=num(x['BJD']);y=num(x['RV']);err=num(x['e_RV'])
            n=int(t)-2400000
        if not np.isfinite(t+y+err)or abs(y)>5.e5 or err<=0:bad['nonphysical']+=1;continue
        records.append((n,t,y,max(1. if inst=='SP'else .25,err),[num(x[k])for k in AUX[inst]]))
    y=np.array([a[2]for a in records]);med=np.median(y)if len(y)else 0.
    limit=max(40. if inst=='SP'else 25.,5.*mad(y)if len(y)else 0.)
    groups=defaultdict(list)
    for rec in records:
        if abs(rec[2]-med)>limit and mode!='untrimmed':bad['outlier']+=1;continue
        groups[rec[0]].append(rec)
    nights=[]
    for n,g in sorted(groups.items()):
        t,y,s=[np.array([x[i]for x in g])for i in [1,2,3]];w=s**-2;q=w/w.sum()
        if mode=='equal':q[:]=1./len(q)
        value=y@q
        e=np.sqrt(max(1./w.sum(),(y-value)**2@q*(q@q))+(2. if inst=='SP'else .4)**2)
        aux=np.array([x[4]for x in g])
        act={k:np.nanmedian(v)if np.isfinite(v).any()else np.nan for k,v in zip(AUX[inst],aux.T)}
        nights.append(dict(star=star,inst=inst,mode=mode,night=n,n=len(g),bjd=t@q,rv=value,err=e,**act))
    stats=dict(star=star,inst=inst,mode=mode,requested=len(tab),used=sum(x['n']for x in nights),nights=len(nights),sigma='',scatter='',failures=json.dumps(dict(bad),sort_keys=True))
    if len(nights)<12:return None,stats,nights
    t,y,e=[np.array([r[k]for r in nights])for k in ['bjd','rv','err']]
    act={k:np.array([x[k]for x in nights])for k in AUX[inst]}
    stats.update(sigma=np.median(e),scatter=mad(y))
    return Bag(star=star,inst=inst,t=t,y=y-np.median(y),e=e,act=act),stats,nights
def reduced(data):
    sets=defaultdict(list);stats=[];catalog=[]
    flags=['primary','alternate','equal','untrimmed','minus','ccf']
    for (star,inst),tab in data.items():
        cache={}
        for mode in flags:
            key=mode
            if mode in ['minus','ccf']and inst!='SP'or mode=='alternate'and inst=='HN':key='primary'
            if key not in cache:
                q,s,rows=reduce(star,inst,tab,key)
                stats.append(s);cache[key]=q
                if key=='primary':
                    cols=sorted(set(sum(AUX.values(),[])))
                    for r in rows:catalog.append({**{k:r[k]for k in 'star inst mode night n bjd rv err'.split()},**{k:r.get(k,'')for k in cols}})
            if cache[key]is not None:sets[star,mode].append(cache[key])
    return sets,stats,catalog
