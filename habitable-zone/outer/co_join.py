"""Compare ESO IDs and date masks with all earlier available measurements. No velocities."""
from co_time import *
TIMELOCK='a7c121c8a8b3a766717f8168d85f4c9f4d017e06a98d53a1bea9391742b469cf'
DAY=C/'dates'
def previous():
    p=DAY/'past.csv.gz';q=DAY/'previous_ids.csv.gz';m=raw(DAY/'past.json')
    if m['allocation']!=TIMELOCK or dig(p)!=m['output'] or dig(q)!=m['previous_ids']:raise ValueError('historical digest')
    ids={x['adp']for x in read(q)};past=read(p)
    if len(past)!=24372 or len(ids)!=4651:raise ValueError('historical sample')
    return past,ids
def visits():
    obs=[];seen=set()
    for r in allowed(TIMELOCK):
        p=DAY/(r['id']+'_'+r['source']+'.csv.gz')
        m=raw(p.with_suffix('.json'))
        if m['allocation']!=TIMELOCK or m['extracted']!=dig(p):raise ValueError('ESO digest')
        for x in confirm(r,read(p)):
            adp=key(x['obs_publisher_did'])
            if adp in seen:raise ValueError('reused ADP')
            seen.add(adp)
            t0=num(x['t_min']);d=num(x['t_exptime'],0.)
            jd=2400000.5+t0+max(0.,d)/172800.
            obs.append(dict(id=r['id'],host=r['host'],inst=x['instrument_name'],adp=adp,alias=x['target_name'],jd=jd,seconds=d))
    assert len(obs)==13551
    return obs
def distance(t,prev):
    a=np.sort(prev)
    if not len(a):return np.full(len(t),np.inf)
    i=np.searchsorted(a,t)
    return np.minimum(abs(t-a[np.clip(i-1,0,len(a)-1)]),abs(t-a[np.clip(i,0,len(a)-1)]))
def grouping(t):return np.r_[0,np.cumsum(np.diff(t)>.6)]
def run():
    if (C/'allocation.json').is_file():raise FileExistsError
    past,other=previous();new=visits();allknown={x['adp']for x in past if x['adp']}
    rows=[];log=[]
    for i,name in enumerate(NAMES):
        a=sorted([x for x in new if x['host']==name],key=lambda x:x['jd'])
        base=[x for x in past if x['target']==name]
        ts=np.array([x['jd']for x in a]);grp=grouping(ts)
        banks=np.array([num(x['jd_proxy'])for x in base]+[num(x['bjd'])for x in base if x['bjd']])
        dd=distance(ts,banks);direct=np.array([x['adp']in allknown for x in a])
        held=np.array([x['adp']in other for x in a])
        if held.any():raise ValueError('prior direct exposure discovered')
        invalid=(dd<=.6)|direct|held;mask=np.bincount(grp,weights=invalid)[grp]>0
        for j,r in enumerate(a):
            out=dict(id=r['id'],host=name,inst=r['inst'],adp=r['adp'],alias=r['alias'],jd=round(r['jd'],9),seconds=r['seconds'],group=int(grp[j]),delta=round(float(dd[j]),9),
                     exact_old=int(direct[j]),prior_file=int(held[j]),eligible=int(not mask[j]),future=int(r['jd']>max(banks)+.6))
            rows.append(out)
        for instr in sorted(set(x['inst']for x in a)):
            keep=np.array([x['inst']==instr for x in a])
            valid=keep&~mask;fresh=valid&(ts>max(banks)+.6)
            z=dict(host=name,inst=instr,n=int(sum(keep)),nights=len(set(grp[keep])),direct=int(sum(direct&keep)),prior=int(sum(held&keep)),oldnight=int(sum(keep&(dd<=.6))),eligible=int(sum(valid)),groups=len(set(grp[valid])),later=int(sum(fresh)),futuregroups=len(set(grp[fresh])),span=round(float(np.ptp(ts[valid])),6)if valid.any()else 0.,gap=round(float(min(dd[valid])),6)if valid.any()else '')
            log.append(z);print(name,instr,z['n'],z['nights'],z['direct'],z['eligible'],z['groups'],z['futuregroups'],z['span'],flush=True)
    write(C/'availability.csv',log);write(C/'epochs.csv.gz',rows)
if __name__=='__main__':run()
