"""Conditioning, phase and signed-transfer leverage on the registered calendars only."""
from ro_schedule import *
from scipy.stats import ncx2
from scipy.special import ndtr
from sj_dates import angle
from ro_prior import csv_fields
COND=RO/'conditional'
Y=365.2568983
INTERVAL={'HD':(123.5007757065127,466.22951701625993),'GJ':(51.092428585734915,155.67451266812688)}
SM={'HD':.789,'GJ':.65}
GJREF=37.5
def mk():
    data=[]
    s0=read(CAL/'hd_D.csv')
    s1=read(CAL/'hd_R.csv')
    for r in s0+s1:
        data.append(dict(host='HD',source='q08',key=int(r['recno']),time=num(r['t']),night=int(r['night']),arm={'HARPS03_3.2.5':'A','HARPS15_3.2.5':'B','HARPN_3.0.1':'N'}[r['arm']],role=r['role'],season=int(r.get('season',-1)),independent_prior=int(r.get('unshared_R',0)),disjoint_all=int(r.get('unshared',0)),omit_GG_GP=0))
    for r in read(CAL/'gj_328.csv'):
        z='D'if int(r['season'])<3 else'R'if int(r['unshared'])else'X'
        data.append(dict(host='GJ',source='mjump',key=int(r['recno']),time=num(r['t']),night=int(r['night']),arm='G',role=z,season=int(r['season']),independent_prior=int(r['unshared_R']),disjoint_all=int(r['unshared']),omit_GG_GP=int(min(num(r['GGall']),num(r['GPall']))<=1.02)))
    for h,count in [('HD',[191,97,42]),('GJ',[97,32,1])]:
        if [sum(x['host']==h and x['role']==y for x in data)for y in 'DRX']!=count:raise ValueError('roles')
        if min(abs(x['time']-y['time'])for x in data for y in data if x['role']=='D'and y['role']=='R'and x['host']==y['host']==h)<=1.02:raise ValueError('shared')
    gj=[x for x in data if x['host']=='GJ']
    if min(abs(x['time']-y['time'])for x in data for y in gj if x['arm']=='N')<=1.02:raise ValueError('common nights')
    return data
def amplitude(h,p):return .08946*(365.25/np.asarray(p))**(1./3.)*SM[h]**(-2./3.)
def positions():
    g=Path('../ttv/conservative/pairs.csv');cols='KIC ra dec'.split();v=csv_fields(g,cols)
    if len(v)!=46:raise ValueError('Kp')
    out=[]
    for x in read(RO/'stars.csv'):
        sep=min(angle(x,num(w['ra']),num(w['dec']),y)for w in v for y in (1991.,2000.,2016.,2020.,2026.,2028.))
        if sep<400.:raise ValueError('late')
        out.append(dict(tic=x['tic'],program='Kepler conservative',fields=' '.join(cols),n=len(v),hash=dig(g),sep=sep))
    return out
def matrix(h,t,arm,mode):
    x=(t-np.mean(t))/np.ptp(t);cols=[1.*(arm==k)for k in sorted(set(arm))]
    if mode in ('transfer','offset'):
        if mode=='transfer':cols.append(x)
    elif h=='HD':
        cols.extend([x,*[harmonic(t,p)for p in (6.49164,16.8124,61.376,36.05,18.025,2432.)]])
        if mode=='strict':cols.extend([harmonic(t,p)for p in (Y,35.75461851,42.87926489)])
    elif h=='GJ':
        cols.extend([x,x*x,harmonic(t,GJREF)])
        if mode!='future':cols.extend([x**3,harmonic(t,241.8),harmonic(t,18.75)])
        if mode=='strict':cols.extend([harmonic(t,35.),harmonic(t,40.),harmonic(t,Y),harmonic(t,120.9)])
    return np.column_stack(cols)
def summary(plan):
    out=[]
    for h in ['HD','GJ']:
        phases=np.arange(48)*2.*np.pi/48;hi=np.c_[np.cos(phases),np.sin(phases)]
        p=np.geomspace(*INTERVAL[h],461)
        for role in ('D','R','R21','R11')if h=='HD'else ('D','R','D_without_GG_GP'):
            rows=[r for r in plan if r['host']==h and r['role']==role[0]and (role!='R21'or r['independent_prior'])and (role!='R11'or r['disjoint_all'])and(role!='D_without_GG_GP'or not r['omit_GG_GP'])]
            arm=np.array([r['arm']for r in rows]);t=np.array([r['time']for r in rows]);n=len(t)
            w=np.column_stack([harmonic(t,p0)for p0 in p])
            mods=('normal','strict') if role[0]=='D'else ('offset','transfer') if n<=21 else ('normal','strict','transfer')if h=='HD'else ('future','transfer')
            for mod in mods:
                X=matrix(h,t,arm,mod)
                u,s,v=np.linalg.svd(X,full_matrices=False);q=u[:,s>np.max(s)*1.e-10]
                if n-q.shape[1]<6:raise ValueError('rank')
                b=(w-q@(q.T@w)).reshape(n,len(p),2);gram=np.einsum('ijk,ijl->jkl',b,b)
                g=np.einsum('ab,pbc,ac->pa',hi,gram,hi)
                if np.min(g)<-1.e-8:raise ValueError('invalid projection')
                lever=np.sqrt(np.maximum(0.,g))*amplitude(h,p)[:,None]
                for sig in (1.5,1.8,2.2,3.):
                    for m in (3.,8.,10.):
                        z=m*lever/sig;th=5.3 if role[0]=='D'else 3.5
                        out.append(dict(host=h,role=role,n=n,mode=mod,rank=q.shape[1],dof=n-q.shape[1],duration=np.ptp(t),mass=m,K50=float(np.median(m*amplitude(h,p))),noise=sig,zmin=np.min(z),z10=np.quantile(z,.10),z50=np.median(z),z90=np.quantile(z,.90),zmax=np.max(z),favorable=np.mean(z>=th),threshold=th))
    return out
def main():
    out=mk();geo=summary(out);guard=positions()
    if COND.exists()or(RO/'allocation.json').exists():raise ValueError('advanced')
    COND.mkdir();write(COND/'calendar.csv',out);write(COND/'sensitivity.csv',geo);write(COND/'late.csv',guard)
    print('late',min(r['sep']for r in guard))
    for r in geo:
        if r['noise']==1.8 and r['mass']==10.:print(*(r[k]for k in ('host','role','n','mode','rank')),*(round(float(r[k]),3)for k in ('z50','z90','favorable')))
if __name__=='__main__':main()
