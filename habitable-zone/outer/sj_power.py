"""Conditional recovery leverage. No velocity measurements or archive access."""
from sj_dates import *
from sj_resume import SKIP,ADD,confirm
CODE='d2357fc0d4533a7b4fcd41f23715baf1691db99ff9b09faa8312db6774dc3ff0'
KNOWN={'GJ1151':[389.7],'Gl849':[1925.31,5990.],'Gl317':[695.69,6500.],'Gl447':[9.8658],'Gl436':[2.64388312],'V* YZ Cet':[2.02087,3.05989,4.65626],'Gl617B':[]}
ROT={'GJ1151':140.,'Gl849':40.45,'Gl317':57.5,'Gl447':123.,'Gl436':44.1,'V* YZ Cet':68.28,'Gl617B':42.2}
CONTROL={'GJ1151':[(389.7,3.1)],'Gl849':[(1925.31,24.85)],'Gl317':[(695.69,71.39)],'Gl447':[(9.8658,1.39)],'Gl436':[(2.64388312,17.09)],'V* YZ Cet':[(2.02087,1.31),(3.05989,1.84),(4.65626,1.54)],'Gl617B':[]}
def stable_times():
    confirm(dig(ADD));reg=validate(CODE)
    old=read(OLD);known_ids={z['key']for z in old};cached=read(SP/'allocation.csv.gz')
    adopted=set(z['key']for z in cached);claimed=set(int(z['night'])for z in cached)
    held=set(int(z['night'])for z in cached if z['decision']=='R')
    prior_nights=set();by_key=defaultdict(list)
    for r in old:
        if r['bjd']:by_key[r['key']].append(float(r['bjd'])-2400000.5)
    fixed={};stars={};fo=set()
    for t in reg['cadc']:
        meta=json.loads((DST/(t['id']+'.json')).read_bytes());f=DST/(t['id']+'.csv.gz')
        if ('problem'in meta and t['id']!='a06')or meta['registration']!=CODE or meta['output']!=dig(f):raise ValueError('timing receipt')
        a=read(f)
        if t['id']=='a06':
            a=[z for z in a if z['uri']!=SKIP];verify(a,dict(t,count=789))
        else:verify(a,t)
        if 'keys'in t:
            for v in a:fixed[product(v['uri'])]=float(v['mjd_start'])
        else:
            obs={product(v['uri'])for v in a}
            if obs&(fo|known_ids|adopted):raise ValueError('prior product overlap')
            fo.update(obs);stars[t['star']]=a
    if known_ids!=set(by_key)|set(fixed)or len(fo)!=3821:raise ValueError('coverage')
    for k,y in by_key.items():
        if np.ptp(y)>.1:raise ValueError('inconsistent old date')
        for z in y:prior_nights.update([math.floor(z-.012),math.floor(z+.012)])
    undated={int(z)for z in fixed.values()};prior_nights.update(undated)
    # Protect every previously registered EP2 night even if now spent, plus every still reserved SPIRou night.
    blocked=held|undated
    for r in old:
        if 'ep2' in r['source'].lower():
            for z in by_key.get(r['key'],[]):blocked.update([math.floor(z-.012),math.floor(z+.012)])
    optical=defaultdict(list);log=json.loads((DST/'optical.json').read_bytes())
    if log['registration']!=CODE or len(log['files'])!=len(reg['prior']):raise ValueError('optical')
    roll=[]
    for i,r in enumerate(log['files']):
        if r['n']==0:continue
        f=DST/('p%02d.csv.gz'%i)
        if dig(f)!=r['output']:raise ValueError('prior dates')
        v=read(f);assert len(v)==r['n']
        times=defaultdict(list)
        for sample in v:
            vals=[]
            for key,delta in [('bjd',2400000.5),('BJD',2400000.5),('drs_bjd',2400000.5),('t_min',0.),('obs_start_mjd',0.),('mjd_obs',0.),('rjd',.5)]:
                u=num(sample.get(key))
                if np.isfinite(u)and u>0:
                    if key=='rjd'and u>2e6:delta=2400000.5
                    if key=='bjd'and 40000<u<65000:delta=.5
                    if key=='drs_bjd'and 40000<u<65000:delta=.5
                    if not 25000<u-delta<62000:raise ValueError('date scale '+str((i,key,int(u))))
                    vals.append(u-delta)
            if not vals:raise ValueError('unknown prior date '+str(i))
            times[sample['star']].extend(vals);optical[sample['star']].extend(vals)
        for star,y in times.items():
            roll.append(dict(star=star,id=i,records=sum(u['star']==star for u in v),nights=len(set(np.floor(y))),min_mjd=min(y),max_mjd=max(y)))
    for v in read('quiet/parts.csv'):
        if v['host']=='GJ 1151':optical['GJ1151'].append(float(v['time_jd'])-2400000.5)
    windows=[]
    for t in read('outerrv/screen/observations.csv'):
        if t['tic']=='118608254':windows.append((float(t['btjd_start'])+56999.5-2,float(t['btjd_end'])+56999.5+2))
    for t in read('outerrv/roles.csv'):
        if t['tic']=='118608254'and t['role']!='D':
            sector=int(t['sector']);start=58324+(sector-1)*27.31
            windows.append((start-100,start+130))
    out=[];tot=[]
    for star,rows in stars.items():
        ids=sorted(set(int(num(v['mjd_start']))for v in rows));beg=[];opt=np.array(optical[star])
        for day in ids:
            q=[v for v in rows if int(num(v['mjd_start']))==day]
            dates=np.asarray([.5*(float(x['mjd_start'])+float(x['mjd_end']))for x in q])
            if np.any(np.floor(dates)!=day):raise ValueError('night ambiguity')
            near=float(np.min(np.abs(dates[:,None]-opt[None,:])))if len(opt)else np.inf
            same=bool(near<=1.0 or np.any(np.floor(opt)==day))
            xg=star=='Gl317'and any(lo<=day+1 and day<=hi for lo,hi in windows)
            unused=day not in claimed and day not in prior_nights
            novel=unused and not(same or xg)and star!="Gl617B"
            d_ok=day not in blocked and not xg and star!="Gl617B"
            item=dict(star=star,night=day,mean_mjd=float(np.mean(dates)),exposures=len(q),overlap_SP=int(day in claimed),overlap_IR=int(day in prior_nights),protected=int(day in blocked),near_optical=round(near,5),overlap_optical=int(same),overlap_xg=int(xg),eligible_D=int(d_ok),unused=int(unused),eligible_R=int(novel))
            out.append(item);beg.append(item)
        total=lambda k:sum(w[k]for w in beg)
        tot.append(dict(star=star,products=len(rows),nights=len(ids),span=ids[-1]-ids[0],**{k:total(k)for k in ['overlap_SP','overlap_IR','protected','overlap_optical','overlap_xg','eligible_D','unused','eligible_R']}))
    return roll,out,tot
def conditional(star,t,period,stress=False,omit=None):
    if isinstance(period,list):period=np.array(period)
    x=np.asarray(t);x=(x-x.mean());A=[np.ones(len(x)),x/np.ptp(x)]
    for k in KNOWN[star]+([ROT[star],365.25]if stress else[]):
        if omit==k or k>6.*np.ptp(x):continue
        phi=x*2*np.pi/k;A.extend([np.sin(phi),np.cos(phi)])
    X=np.column_stack(A)
    y=x[:,None]*(2*np.pi/period[None,:])
    b=np.stack([np.sin(y),np.cos(y)],axis=-1).reshape(len(t),-1)
    b-=X@np.linalg.lstsq(X,b,rcond=1e-7)[0]
    B=b.reshape((len(t),len(period),2))
    values=np.maximum(np.linalg.eigvalsh(np.einsum('npi,npj->pij',B,B)),0.)
    # Eigenaxes absorb the sky phase. Lower decile uses the exact distribution of sin^2 phi.
    rms=np.sqrt(np.mean(values,axis=1));p10=np.sqrt(values[:,0]+(values[:,1]-values[:,0])*np.sin(.05*np.pi)**2)
    return rms,p10
def expected(a):
    ans=[]
    for row in read(SJ/'stars.csv'):
        s=row['target_name'];m=num(row['mass']);lo=num(row['pin']);hi=num(row['pout'])
        for key in ['total','eligible_D','unused','eligible_R']:
            ts=np.array([z['mean_mjd']for z in a if z['star']==s and (key=='total'or z[key])],float)
            if len(ts)<6:continue
            for stress in [False,True]:
                for mass in (3.,10.,*[-k for k in range(1,1+len(CONTROL[s]))]):
                    if mass>0:
                        p=np.geomspace(lo,hi,192)
                        K=.08946*mass*(365.25/p)**(1./3.)*m**(-2/3.);ref=None
                    else:
                        ref,k=CONTROL[s][-int(mass)-1];p=np.array([ref]);K=np.array([k])
                    rms,p10=conditional(s,ts,p,stress,ref)
                    for noise in (2.,4.,6.):
                        a1=rms*K/noise;b1=p10*K/noise
                        ans.append(dict(star=s,subset=key,n=len(ts),span=float(np.ptp(ts)),stress=int(stress),mass=mass if mass>0 else '',control=ref or '',sig=noise,rms_med=np.median(a1),phase10_med=np.median(b1),fraction_3=np.mean(b1>=3.),fraction_5=np.mean(b1>=5.),best10=np.max(b1)))
    return ans
def run():
    roll,a,tot=stable_times()
    for t in tot:print(t['star'],t['products'],t['nights'],'D available',t['eligible_D'],'new',t['unused'],'reserve',t['eligible_R'])
    b=expected(a)
    for label,records in [('historical',roll),('calendar',a),('counts',tot),('power',b)]:
        f=SJ/(label+'.csv')
        if f.exists():
            if read(f)!=[{k:str(v)for k,v in t.items()}for t in records]:raise ValueError('replay '+str(f))
        else:write(f,records)
if __name__=='__main__':run()
