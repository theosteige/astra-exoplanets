"""GJ 1151: pre-access role support, observer-night masks and conditional velocity power."""
from sj_power import *
import urllib.parse
JV=Path('joint1151');LABEL='GJ1151'
Q=Path('quiet')
def qr_receipts():
    sources=read(Q/'parts.csv');t=read(Q/'dates/q02.csv')
    receipt=json.loads((Q/'dates/q02.json').read_bytes());headers=urllib.parse.parse_qs(urllib.parse.urlparse(receipt['url']).query)
    if headers['-out']!=['recno,BJD']or headers['-source']!=['J/A+A/671/A50/tablec2']or dig(Q/'dates/q02.csv')!=receipt['extracted']:raise ValueError('old q02 projection')
    if len(t)!=101 or any(set(r)!={'id','recno','raw_time','time_jd','instrument'}for r in t):raise ValueError('old fields')
    if not {'q01.csv'}<={p.name for p in (Q/'discovery').glob('q*.csv')}<={'q00.csv','q01.csv','q05.csv'}:raise ValueError('observations')
    previous=JV/'qr_manifest.json'
    old=json.loads(previous.read_bytes());files=old['files'];recorded=sorted(f for f in files if f.startswith('quiet/discovery/'))
    if recorded!=[f'quiet/discovery/q0{i}.json'for i in (0,1,5)]:raise ValueError('prior releases')
    for p in ['quiet/dates/q02.csv','quiet/dates/q02.json','quiet/parts.csv','quiet/reaudit.json',*recorded]:
        if dig(Path(p))!=files[p]:raise ValueError('old QR integrity '+p)
    known=json.loads((Q/'reaudit.json').read_bytes())
    history=next(k for k in known['tests']if k['host']=='GJ 1151')
    if history['reserve']!=30 or history['prior']!=71 or history['min_r_prior_days']<21:raise ValueError('historic checks')
    d=[r for r in sources if r['host']=='GJ 1151'and r['role']=='discovery']
    opened=json.loads((Q/'discovery/q01.json').read_bytes())
    if len(d)!=44 or dig(Q/'discovery/q01.csv')!=opened['extracted']:raise ValueError('earlier D')
    q02={u['recno']:u for u in t}
    all_c=[r for r in sources if r['id']=='q02']
    if len(all_c)!=101 or any(q02[x['recno']]['raw_time']!=x['raw_time'] for x in all_c):raise ValueError('date')
    if Counter(x['role']for x in all_c)!={'reserve':30,'exclude':71}:raise ValueError('old roles')
    t=[x for x in all_c if x['role']=='reserve']
    dr=read(DST/'p00.csv.gz')
    a=[v for v in dr if v['object']=='J11509+483'and v['star']==LABEL]
    if len(a)!=71:raise ValueError('DR1 count')
    old_dr=np.array(sorted(num(v['bjd'])for v in a))
    same=np.array(sorted(num(v['time_jd'])for v in all_c if v['role']=='exclude'))
    if np.max(abs(same-old_dr))>.001:raise ValueError('matching')
    return t,d,old_dr,dict(previous=dig(previous),q02_metadata_fields=headers['-out'][0],recorded=recorded,verified_history=history,max_DR1_date_error_days=float(np.max(abs(same-old_dr))))
def masks():
    t,d,dr,h=qr_receipts();dates=np.array([num(r['time_jd'])for r in t]);hn=np.array([num(r['time_jd'])for r in d])
    other=[]
    for r in read(Q/'parts.csv'):
        if 'CARM'in r['instrument']and r['host']!='GJ 1151':other.append((r['host'],num(r['time_jd'])))
    for key in ['v01','v11']:
        for r in read(Path('north/time')/(key+'.csv')):
            if 'CARM'in r['instrument']:other.append((key,num(r['time_jd'])))
    otherjd=np.asarray([s[1]for s in other]);test=[]
    for x,b in zip(t,dates):
        mn=min(abs(hn-b));k=np.argmin(abs(otherjd-b));gap=abs(otherjd[k]-b)
        test.append(dict(id='q02',recno=x['recno'],raw_time=x['raw_time'],bjd=b,dr_gap=min(abs(dr-b)),hn_gap=mn,other=other[k][0],other_gap=gap,
                        role='possible-test'if min(mn,gap,min(abs(dr-b)))>1.01 else 'closed-exclude'))
    arms=read(SJ/'calendar.csv');spectra=[]
    for i,key in enumerate([LABEL,'Gl436']):
        r=read(DST/('a00.csv.gz'if not i else'a05.csv.gz'))
        active=[];records=0
        for u in arms:
            if u['star']!=key or u['eligible_D']!='1':continue
            v=[x for x in r if int(num(x['mjd_start']))==int(u['night'])];assert len(v)==int(u['exposures'])
            tsec=np.array([.5*(num(s['mjd_start'])+num(s['mjd_end']))+2400000.5 for s in v])
            if np.min(abs(tsec[:,None]-dates))<=1.02:continue
            active.append((tsec.mean(),v))
        if i:
            # Twenty equally ranked, date-selected control nights. No optimization on measurements.
            pick=np.rint(np.linspace(0,len(active)-1,20)).astype(int)
            if len(set(pick))!=20:raise ValueError('too few controls')
            active=[active[j]for j in pick]
        for jd,v in active:
            spectra.extend(dict(star=key,mode='control'if i else 'science',key=product(x['uri']),uri=x['uri'],mjd=num(x['mjd_start']),end=num(x['mjd_end']),night=int(num(x['mjd_start'])),duration=num(x['exposure']),approx_jd=jd)for x in v)
            records+=len(v)
        h[key]=dict(nights=len(active),products=records)
    possible=np.array([num(r['bjd'])for r in test if r['role']=='possible-test'])
    h.update(test=len(possible),original=len(t),gap_carm=min(abs(possible[:,None]-dr).min(axis=1)),gap_hn=min(abs(possible[:,None]-hn).min(axis=1)),gap_other=min(abs(possible[:,None]-otherjd).min(axis=1)))
    mid=lambda a:np.array([np.mean(a[np.floor(a)==k])for k in np.unique(np.floor(a))])
    sets={'DR1':mid(dr),'HN':mid(hn),'IR':np.array(sorted({r['approx_jd']for r in spectra if r['star']==LABEL})),'R':possible,'ctrl':np.array(sorted({r['approx_jd']for r in spectra if r['star']=='Gl436'}))}
    return h,sets,spectra,test
def proj(a,periods,stress):
    # Shared circular orbit at fixed trial period, per-instrument nuisance, all velocity units m/s.
    t=np.asarray(a)-2459000.;X=[np.ones(len(t)),(t-t.mean())/np.ptp(t)]
    for per in [389.7] + ([140.,70.,365.25]if stress else[]):
        if np.ptp(t)<.45*per:continue
        phi=2*np.pi*t/per;X.extend([np.sin(phi),np.cos(phi)])
    U=np.column_stack(X)
    h=t[:,None]*(2*np.pi/periods[None,:]);V=np.stack([np.sin(h),np.cos(h)],axis=-1).reshape(len(t),-1)
    V-=U@np.linalg.lstsq(U,V,rcond=1.e-8)[0]
    return V.reshape((len(t),len(periods),2))
def power():
    h,sets,sp,t=masks();row=next(x for x in read(SJ/'stars.csv')if x['target_name']==LABEL)
    p=np.geomspace(max(num(row['pin']),9.238750015703936),min(num(row['pout']),39.24766871743714),192)
    hk=.08946*(365.25/p)**(1./3.)*num(row['mass'])**(-2/3.)
    results=[]
    for stress in [0,1]:
        X={k:proj(a,p,stress)for k,a in sets.items()if k!='ctrl'}
        th=(np.arange(64)+.5)*np.pi/64.
        for level,e in [('low',dict(DR1=2.,HN=2.,IR=3.,R=2.)),('standard',dict(DR1=2.5,HN=2.5,IR=4.,R=2.5)),('high',dict(DR1=3.5,HN=3.5,IR=6.,R=3.5))]:
            geom={k:np.sum((u[:,:,0,None]*np.cos(th)+u[:,:,1,None]*np.sin(th))**2,axis=0)/e[k]**2 for k,u in X.items()}
            for mass in [1.,3.,5.,10.]:
                z={k:np.sqrt(v)*hk[:,None]*mass for k,v in geom.items()}
                d=np.sqrt(z['HN']**2+z['DR1']**2+z['IR']**2)
                results.append(dict(stress=stress,noise=level,mass=mass,HN=np.median(z['HN']),DR1=np.median(z['DR1']),IR=np.median(z['IR']),D=np.median(d),R=np.median(z['R']),D10=np.quantile(d,.1),R10=np.quantile(z['R'],.1),frac6and4=np.mean((d>=6)&(z['R']>=4)),frac6and5=np.mean((d>=6)&(z['R']>=5)),noIR_frac6and4=np.mean((np.hypot(z['HN'],z['DR1'])>=6)&(z['R']>=4))))
    c=sets['ctrl'];s=-np.sin(2*np.pi*(c-2454510.80162)/2.64388312)
    Z=np.column_stack([np.ones(len(c)),c-c.mean()])
    h['ctrl_z_6ms']=float(np.linalg.norm(s-Z@np.linalg.lstsq(Z,s,rcond=None)[0])*17.09/6.)
    h['nights']={k:len(v)for k,v in sets.items()}
    return h,sp,t,results
def run():
    h,sp,t,results=power()
    for f,v in [('potential.csv',sp),('withheld.csv',t),('geometry.csv',results)]:
        target=JV/f
        if not target.exists():write(target,v)
        elif read(target)!=[{k:str(q)for k,q in u.items()}for u in v]:raise ValueError('replay '+f)
    note=JV/'precheck.json'
    if not note.exists():jwrite(note,h)
    elif json.loads(note.read_bytes())!=h:raise ValueError('replay')
    print(h['nights'],h[LABEL],h['Gl436'],round(h['ctrl_z_6ms'],3))
    for v in results:
        if v['mass']in [3.,5.]and v['noise']=='standard':print(v['stress'],v['mass'],np.round([v[z]for z in ['D','R','frac6and4','noIR_frac6and4']],3))
if __name__=='__main__':run()
