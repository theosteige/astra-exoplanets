"""Exposure and observing-night traceability for HD 176986 and GJ 328."""
from ro_transport import *
T2='5bae78f566b1fc24d100a5fd6e2a4f8d3ac47d1137e18a340457a42cf377ffe6'
def loadtimes():
    verify2(T2)
    s=plan()['projections']
    vals={a['id']:inspect(a,TLOCK)for a in s[:-1]};vals['gaps328']=receipt(T2)
    return vals
def prior_match(vals):
    out=[];src=vals['native']
    for arm,member,label,prefix in [('DACE','dace','file_rootname',''),('ESO','forecast','obs_publisher_did','ivo://eso.org/ID?')]:
        labels=defaultdict(list)
        for x,t in zip(*vals[member]):labels[x[label]].append(t)
        for x,t in zip(*src):
            if x['source']!=arm:continue
            idx=prefix+x['obs'];tt=labels[idx]
            if not tt or max(abs(v-t)for v in tt)>.02:raise ValueError('ID mismatch '+arm)
            out.append(dict(source=arm,obs=x['obs'],time=t,raw=idx,reductions=len(tt),clock_difference=max(abs(v-t)for v in tt),role='excluded'))
    if len(out)!=74 or len(set(x['obs']for x in out))!=74:raise ValueError('count')
    for name in ('nights_DACE','nights_DACEonly','nights_ESO','nights_ESOonly'):
        for x,t in zip(*vals[name]):
            nearest_same=nearest(t,[y['time']for y in out if y['source']==x['source']])
            if nearest_same>.02:raise ValueError('night')
    return out
def local_night(t,hn):return int(np.floor(t+(-17.88 if hn else -70.73)/360.))
def combine(a):return np.concatenate(list(a))
def plan_hd(vals):
    q08,old=projected();g=safeguards()
    a=[x for x in q08 if not x[0].startswith('HARPN')]
    h=[x for x in q08 if x[0].startswith('HARPN')]
    if [int(x[2])for x in a]!=list(range(99,331)) or [int(x[2])for x in h]!=list(range(1,99)):raise ValueError('dates')
    p=vals['prior_targets'][0][0];last=num(p['last_btjd'])+2457000;threshold=num(p['exclude_through_mjd'])+2400000.5
    if abs(last+1.-threshold)>1.e-7:raise ValueError('boundary')
    stop=combine(v[1]for k,v in vals.items()if k in ['forecast','native']or k.startswith('nights_'))
    if min(stop)-threshold<=1.02:raise ValueError('duration')
    available={k:q[1]for k,q in vals.items()if k in ('native','forecast','dace','harps','bank','eso')}
    for k,v in old.items():available['prior_'+k]=np.asarray(v)
    earlier=combine(available.values());all_s=combine([earlier,np.array([t for _,t,i in a])])
    observed=defaultdict(list)
    for row,t in zip(*vals['dace']):
        if row['instrument_group']=='HARPS':observed[local_night(t,False)].append(t)
    days=[];roles=set()
    for k,t,i in a:
        y=local_night(t,False)
        if y in roles:raise ValueError('duplicate HARPS')
        roles.add(y)
        times=np.unique(observed[y])
        z={n:nearest(t,v)for n,v in available.items()}
        role='D' if t<last+.02 and nearest(t,stop)>1.02 else'X'
        if role=='D'and (not len(times)or z['dace']>.1 or max(times)>threshold):raise ValueError('not in DACE')
        days.append(dict(recno=i,arm=k,t=t,night=y,role=role,prior_test=nearest(t,stop),dace_stamps=len(times),dt_min=min(times)-t if len(times)else'',dt_max=max(times)-t if len(times)else'',**z))
    reserved=[];seasons=[];last=-1.e8;season=-1
    for k,t,i in sorted(h,key=lambda x:x[1]):
        if t-last>90.:season+=1
        last=t
        delta=nearest(t,all_s);label='R'if delta>1.02 else'X'
        z={n:nearest(t,v)for n,v in available.items()}
        reserved.append(dict(recno=i,arm=k,t=t,night=local_night(t,True),role=label,season=season,prior=delta,nearest_eligible=nearest(t,[r['t']for r in days if r['role']=='D']),**z,**compare(t,g)))
    if len(set(x['night']for x in reserved))!=98 or sum(x['role']=='D'for x in days)!=191 or sum(x['role']=='R'for x in reserved)!=97:raise ValueError('calendar')
    for x in [r for r in days if r['role']=='D']:
        if nearest(x['t'],[u['t']for u in reserved])<=1.02:raise ValueError('overlap')
    return days,reserved
def gj328(vals,hd):
    g=safeguards();g['ro_all']=np.array([r['t']for r in hd])
    rows=[];last=-1.e8;season=-1;block=-1
    for r,t in sorted(zip(*vals['gaps328']),key=lambda x:x[1]):
        gap=t-last;last=t
        if gap>90.:season+=1
        if gap>1.02:block+=1
        sets=compare(t,g)
        rows.append(dict(recno=r['recno'],t=t,night=local_night(t,True),season=season,block=block,nearest_eso=nearest(t,vals['eso328'][1]),**sets))
    return rows
def evaluate():
    v=loadtimes();a,b=plan_hd(v);m=prior_match(v);j=gj328(v,b)
    inputs={'D':[(r['arm'],r['t'],r['recno'])for r in a if r['role']=='D']}
    for key,opt in [('R',''),('R_disjoint','unshared_R'),('R_strict','unshared')]:
        inputs[key]=[(r['arm'],r['t'],r['recno'])for r in b if r['role']=='R'and(not opt or r[opt])]
    if len(inputs['R_strict'])<=20:del inputs['R_strict']
    p=power(inputs)
    return {'hd_D.csv':a,'hd_R.csv':b,'legacy.csv':m,'gj_328.csv':j,'power.csv':p}
def main():
    if CAL.exists()or(RO/'allocation.json').exists():raise ValueError('sealed')
    out=evaluate();CAL.mkdir()
    for k,v in out.items():write(CAL/k,v);print(k,len(v))
    for k in ('hd_R.csv','gj_328.csv'):
        v=[r for r in out[k]if r.get('role')!='X']
        print(k,len(v),Counter(r['season']for r in v),len(set(r['night']for r in v)),sum(r['unshared_R']for r in v),sum(r['unshared']for r in v))
if __name__=='__main__':main()
