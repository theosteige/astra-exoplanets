"""Night-level exclusions from identity and date projections alone."""
from uv_time import *
from co_geometry import FIBRE
CODE='0b845173799286d4c7fd39f51a00f0dd3497723e3f6dd73e7c01af21c7fe19ef'
def jd(v):
    x=num(v)
    if 0.<x<20000.:x+=2450000.
    if 30000.<x<90000.:x+=2400000.
    if not 2446000.<x<2462000.:raise ValueError('time normalization')
    return x
def times():
    allow(CODE)
    prev=raw(UET/'history.json');sources={}
    if prev['time_lock']!=CODE:raise ValueError('history')
    for f,s in prev['outputs'].items():
        p=Path(f)
        if dig(p)!=s['sha']:raise ValueError(f)
        data=read(p)
        if len(data)!=s['n']:raise ValueError('length')
        sources[p.name.split('.')[0]]=data
    return sources
def sweep(previous):
    objects=chosen()
    d={k:[]for k in IDS};blocked=defaultdict(list);limits=defaultdict(dict);logs=[]
    for x in previous['coord']:
        limits[x['id']][x['column']]=num(x['limit'])
    for x in previous['cutoff']:
        a=next(q for q in objects if q['tic']==x['tic'])
        rowid=a['id'];limit=num(x['exclude_through_mjd'])+2400000.5
        limits[rowid]['previous']=limit
        ds=previous['dace'+x['tic']];legacy=[jd(r['rjd'])for r in ds]
        for r,t in zip(ds,legacy):
            if t>limit:blocked[rowid].append((t,'previous_DACE'))
        for r in previous.get('later',[]):
            if r['tic']==x['tic']:blocked[rowid].append((2400000.5+num(r['t_min']),'previous_ESO'))
        logs.append(dict(id=rowid,legacy=len(ds),after_limit=sum(t>limit for t in legacy),later_eso=sum(r['tic']==x['tic']for r in previous.get('later',[])),end_bjd=max(legacy),cut_bjd=limit))
    out=[];audit=[]
    for rowid in IDS:
        hh,bb,cc=([x for x in previous[k]if x['id']==rowid]for k in ['harps','rvbank2','cls6'])
        lim=limits[rowid];hs=lim.get('split_mjd',np.inf);cs=lim.get('split_bjd',np.inf);end=lim.get('previous',np.inf)
        rawlist=[]
        for r in hh:
            mid=2400000.5+num(r['mjd_obs'])+num(r['exptime'])/172800.;b=jd(r['drs_bjd'])
            if abs(mid-b)>.015:raise ValueError('MJD and BJD')
            why='prongG'if num(r['mjd_obs'])>=hs-.05 else ('previous'if mid>=end-.05 else '')
            if why:blocked[rowid].append((b,why))
            rawlist.append((r,b,why))
        compare=[]
        for r in bb:
            t=jd(r['BJD'])
            candidates=sorted((abs(t-b)*86400.,m['adp_dpid'],why)for m,b,why in rawlist if abs(t-b)*86400.<=100.)
            reason='ambiguous'if len(candidates)>1 else (candidates[0][2]if candidates else 'unmatched')
            if t>=end-.05:reason='previous'
            if t>=2400000.5+hs-.05:reason='prongG'
            name=candidates[0][1]if len(candidates)==1 else ''
            dt=round(candidates[0][0],5)if len(candidates)==1 else ''
            if reason:blocked[rowid].append((t,reason))
            compare.append(dict(id=rowid,bank='rvbank2',target=r['Target'],recno=r['recno'],inst='HARPS',era='H03'if t<FIBRE else'H15',bjd=t,night=int(t),dt_s=dt,legacy=name,reason=reason))
        if len(set(x['legacy']for x in compare if x['legacy']))!=sum(bool(x['legacy'])for x in compare):raise ValueError('duplicate match')
        for r in cc:
            t=jd(r['BJD']);inst=r['Inst']
            if inst not in ('j','k','apf','a'):raise ValueError('instrument')
            reason='prongF'if t>=cs-.05 else ('previous'if t>=end-.05 else '')
            if reason:blocked[rowid].append((t,reason))
            compare.append(dict(id=rowid,bank='cls6',target=r['CPS'],recno=r['recno'],inst=inst,era='C'+inst,bjd=t,night=int(t),dt_s='',legacy=r['ObID'],reason=reason))
        for r in compare:
            conflict={why for t,why in blocked[rowid]if int(t)==r['night']or abs(t-r['bjd'])<.60}
            if conflict and not r['reason']:r['reason']='night-'+','.join(sorted(conflict))
            r['use']=int(not r['reason'])
            out.append(r)
        for r,b,why in rawlist:
            mate=[z for z in compare if z['bank']=='rvbank2'and z['legacy']==r['adp_dpid']]
            audit.append(dict(id=rowid,adp=r['adp_dpid'],bjd=b,reason=why,comparison=mate[0]['recno']if mate else'',eligible_counterpart=int(bool(mate and mate[0]['use']))))
    bad=[dict(id=i,when=t,night=int(t),reason=s)for i in IDS for t,s in sorted(blocked[i])]
    return out,bad,audit,logs
def join_uv(bad,candidates):
    clocks=[];meta=[];known=set()
    for k in IDS:
        rec=UET/(k+'.json');source=rec.with_suffix('.csv')
        r=raw(rec)
        if r['lock']!=CODE or r['id']!=k or r.get('failure'):raise ValueError('request '+k)
        a=[]
        if r['rows']:
            if r['sha_output']!=dig(source):raise ValueError('projection')
            a=read(source)
        if len(a)!=r['rows']:raise ValueError('row count')
        for z in a:
            t=jd(z['BJD']);n=int(t)
            if z['recno']in known or z['Star']!=KEYS[IDS.index(k)]or abs(t-num(z['nominal_jd']))>1.e-7:raise ValueError('UVES identity')
            known.add(z['recno'])
            hits=[x for x in bad if x['id']==k and (int(x['night'])==n or abs(t-num(x['when']))<=.60)]
            same=[x for x in candidates if x['id']==k and x['use']and (int(x['night'])==n or abs(t-num(x['bjd']))<=.60)]
            reason='prior'if hits else ('date-common'if same else '')
            clocks.append(dict(id=k,recno=z['recno'],Star=z['Star'],bjd=t,night=n,reason=reason,reserve=int(not reason)))
    return clocks
def run():
    if (UV/'allocation.json').exists():raise FileExistsError
    eligible,bad,audit,logs=sweep(times())
    write(UV/'legacy_mask.csv.gz',eligible);write(UV/'blocked.csv.gz',bad);write(UV/'raw_matching.csv.gz',audit);write(UV/'prior_dates.csv',logs)
    for k in IDS:
        q=[r for r in eligible if r['id']==k]
        print(k,Counter(x['reason']or'clear'for x in q),len(set(r['night']for r in q if r['use'])))
    uv=join_uv(bad,eligible);write(UV/'uv_mask.csv.gz',uv)
    for k in IDS:
        q=[r for r in uv if r['id']==k]
        print(k,'UV',Counter(x['reason']or'clear'for x in q),len(set(r['night']for r in q if r['reserve'])))
if __name__=='__main__':run()
