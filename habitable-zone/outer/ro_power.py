"""Calendar-only conditional power, using q08 calendars previously projected under QR."""
from nv_base import *
RO=Path('ropes');QR=Path('quiet');STAR='HD 176986'
EXIST=['q08','q09']
MAS=.789
def projected():
    if dig(QR/'time_lock.json')!='a7b0f9925f4698e37ecf3654e20f6a06b577cd430063c7bcdf32d9327a968fcf':raise ValueError('QR')
    q=[]
    for nm in EXIST:
        f=QR/'dates'/(nm+'.csv');doc=json.loads(f.with_suffix('.json').read_bytes())
        if dig(f)!=doc['extracted']:raise ValueError('ledger')
        z=read(f)
        if len(z)!=330 or set(r['id']for r in z)!={nm}:raise ValueError('membership')
        q.append([(r['instrument'],num(r['time_jd']),r['recno'])for r in z])
    a,b=q;ma=defaultdict(list);mb=defaultdict(list)
    for k,t,i in a:ma[k].append(t)
    for k,t,i in b:mb[k].append(t)
    if set(ma)!=set(mb):raise ValueError('instruments')
    for k in ma:
        if not np.allclose(sorted(ma[k]),sorted(mb[k]),atol=1.e-5,rtol=0):raise ValueError('reduction clock drift')
    old=defaultdict(list)
    for r in read(QR/'historical.csv.gz'):
        if r['host']==STAR:old[r['source']].append(num(r['bjd_proxy']))
    if dict((k,len(v))for k,v in old.items())!={'previous':324,'previous-bank':243,'ESO-inventory':236,'southern-inventory':146}:raise ValueError('history')
    return a,old
def harmonic(t,p):
    h=(t-2457500.)*(2*np.pi/p);return np.column_stack([np.cos(h),np.sin(h)])
def fields(t,k,hard):
    x=(t-t.mean())/np.ptp(t)
    h=np.column_stack([(k==arm)*1. for arm in sorted(set(k))])
    terms=[6.49164,16.8124,61.376,36.05,18.025,2432.]
    if hard:terms.extend([365.2568983,35.75461851,42.87926489])
    return np.column_stack([h,x,*[harmonic(t,p)for p in terms]])
def power(rows):
    from scipy.special import ndtr
    from scipy.stats import ncx2
    out=[]
    for name,make in rows.items():
        t=np.array([x[1]for x in make]);k=np.array([x[0]for x in make]);y=np.geomspace(123.5007757065127,466.22951701625993,1001)
        w=np.concatenate([harmonic(t,p)for p in y],axis=1)
        for hard in [0,1]:
            A=fields(t,k,hard);q=np.linalg.qr(A,mode='reduced')[0]
            z=(w-q@(q.T@w)).reshape(len(t),len(y),2);m=np.linalg.eigvalsh(np.einsum('ijk,ijl->jkl',z,z));K=.08946*(365.25/y)**(1./3.)*MAS**(-2./3.)
            for sigma in [1.5,1.8,2.2]:
                for mass in [3.,8.,10.]:
                    sig=mass*K*np.sqrt(m.mean(axis=1))/sigma
                    worst=mass*K*np.sqrt(m[:,0])/sigma
                    test=name.startswith('R')
                    prob=ndtr(sig-3.5)if test else ncx2.sf(5.3**2,2,sig**2)
                    out.append(dict(name=name,dates=len(t),range_days=np.ptp(t),rank=A.shape[1],hard=hard,noise=sigma,mass=mass,medianK=np.median(mass*K),z25=np.quantile(sig,.25),z50=np.median(sig),z75=np.quantile(sig,.75),zbest=max(sig),worst50=np.median(worst),above=float(np.mean(sig>=(3.5 if test else 5.3))),fraction_good_phase=float(np.mean(m[:,0]/len(t)>.20)),simple_power_median=np.median(prob)))
    return out
def initial():
    a,old=projected()
    harm=[r for r in a if not r[0].startswith('HARPN')];hn=[r for r in a if r[0].startswith('HARPN')]
    pre=list(v for vv in old.values()for v in vv)+[r[1]for r in harm]
    q={'Dmax':harm,'Dprev':[r for r in harm if min(abs(v-r[1])for v in old['previous'])<.10],'Dbank':[r for r in harm if min(abs(v-r[1])for v in old['previous-bank'])<.10],'Rmax':[r for r in hn if min(abs(v-r[1])for v in pre)>1.02]}
    if list(map(len,q.values()))!=[232,190,163,97]:raise ValueError('roles')
    return power(q)
if __name__=='__main__':
    out=RO/'calendar_only.csv'
    if out.exists()or(RO/'time_lock.json').exists():raise ValueError('sealed')
    rows=initial();write(out,rows)
    for r in rows:
        if r['noise']==1.8 and r['mass']==10.:print(r['name'],r['hard'],[round(r[k],3)for k in ('z50','zbest','above','fraction_good_phase','simple_power_median')])
