"""Allocate strictly chronological discovery and holdout nights without instrument-night reuse."""
from sp_time import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix
import warnings
TLOCK='82c03159f3caedcb741af9d1995a8193031c469f23e529a02fade1638aa5e37d'
# Number of nights before a seasonal gap in that star's public date records.
CUT=[98,78,91,71,39,84,249]
NIGHT_COUNTS=[167,127,125,107,87,134,433]
def times_only():
    a=allowed_t(TLOCK);reg=raw(OBS/'previous.json')
    if reg['registered']!=TLOCK or reg['output']!=dig(OBS/'previous.csv.gz'):raise ValueError('history')
    prior=read(OBS/'previous.csv.gz')
    odometers={z['key']for z in prior};date=np.array([num(z['bjd'])for z in prior if num(z['bjd'])>0.])
    if (len(prior),len(odometers),len(date))!=(12491,9752,10318):raise ValueError('prior product count')
    seen=set();out=[];history=[]
    for i,q in enumerate(a):
        p=OBS/(q['id']+'.csv.gz');m=raw(OBS/(q['id']+'.json'))
        if m.get('problem')or m['output']!=dig(p)or m['registered']!=TLOCK:raise ValueError('CADC metadata')
        rows=read(p);verify(rows,q)
        keys={product(x['uri'])for x in rows}
        if len(keys)!=q['n']or keys&seen or keys&odometers:raise ValueError('exposure duplication')
        seen.update(keys)
        mjd=np.array([.5*(num(z['mjd_start'])+num(z['mjd_end']))for z in rows]);nights=np.floor(mjd).astype(int)
        if np.any(np.diff(mjd)<0)or np.any(grouping(mjd)!=np.unique(nights,return_inverse=True)[1]):raise ValueError('not grouped by Hawaiian night')
        n=np.unique(nights);cut=CUT[i];assert len(n)==NIGHT_COUNTS[i] and n[cut]-n[cut-1]>100
        if min(mjd-nights)<0. or max(mjd-nights)>=1.:raise ValueError('bad MJD')
        # Approximate barycentric times, for timing diagnostics only. Different sky positions
        # can have the same BJD instant. Exposure identity in CADC is fixed by CFHT odometer.
        tt=Time(mjd,format='mjd',scale='utc').tdb
        earth=get_body_barycentric('earth',tt,ephemeris='builtin').xyz.to_value('au').T
        radec=np.array([sky(z)for z in rows]);jd=tt.jd+np.sum(earth*radec,axis=1)*499.0047838/86400.
        sep=distance(jd,date)*86400.
        history.append(dict(star=q['star'],records=len(rows),common_products=len(keys&odometers),prior_references=len(prior),prior_unique=len(odometers),prior_bjd=len(date),
                       min_seconds=round(float(np.min(sep)),3),within_20s=sum(sep<20.),within_60s=sum(sep<60.),nights=len(n),past=cut,later=len(n)-cut,gap=int(n[cut]-n[cut-1])))
        for ix,row in enumerate(rows):
            planned='D'if nights[ix]<n[cut]else 'R'
            out.append(dict(id=q['id'],star=q['star'],role=q['role'],uri=row['uri'],key=product(row['uri']),public=row['public_date'],mjd=round(mjd[ix],9),approx_bjd=round(jd[ix],8),duration=row['exposure'],night=int(nights[ix]),wanted=planned))
    return out,history
def optimize(records):
    # Binary decision per observing night shared by all seven stars. Reserve on 1.
    allnight=np.unique([v['night']for v in records]);n=len(allnight);groups={}
    for k in PLAN:
        for mode in ('D','R'):groups[(k,mode)]=np.searchsorted(allnight,np.unique([v['night']for v in records if v['star']==k and v['wanted']==mode]))
    coeff=[];bound=[];score=np.zeros(n+1);score[-1]=-100.
    def clause(group,mode,weight,low,track=True):
        r=np.zeros(n+1);r[group]=1. if mode=='R'else -1.;r[-1]=-len(group)if track else 0.
        coeff.append(r);bound.append((low if not track else 0.)-(0 if mode=='R'else len(group)))
        score[:-1]-=weight*r[:-1]/len(group)
    for (star,mode),g in groups.items():
        clause(g,mode,1.,0.,True)
        min_n=([48,40,45,40,29,50,140]if mode=='D'else [36,29,26,25,26,29,90])[PLAN.index(star)]
        clause(g,mode,.3,min_n,False)
        for part in np.array_split(g,4):clause(part,mode,.02,max(1,int(.33*len(part))),False)
    # Deterministic tie weights do not use any measurement, test time or prior detection.
    score[:-1]+=np.random.default_rng(432812).normal(0.,.00002,size=n)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected.*')
        ans=milp(score,integrality=np.r_[np.ones(n),0],bounds=Bounds(0.,1.),constraints=LinearConstraint(csr_matrix(coeff),np.array(bound),np.inf),options=dict(threads=1,time_limit=12.,mip_rel_gap=1.e-6))
    if ans.x is None:raise ValueError(ans.message)
    print('optimizer',n,'nights',ans.status,'floor',ans.x[-1],flush=True)
    alloc={k:'R'if x>=.5 else 'D'for k,x in zip(allnight,ans.x[:n])}
    table=[dict(v,decision=alloc[v['night']]if v['wanted']==alloc[v['night']]else 'X')for v in records]
    return table
def summarize(table):
    log=[]
    def union(x):return {r['night']for r in table if r['decision']==x}
    if union('D')&union('R'):raise ValueError('shared night')
    for star in PLAN:
        q=[v for v in table if v['star']==star];data={}
        for arm in ('D','R','X'):
            times=np.array([num(r['mjd'])for r in q if r['decision']==arm])
            data.update({arm+'_n':len(times),arm+'_nights':len(set(np.floor(times))),arm+'_span':round(np.ptp(times),3)if len(times)>0 else 0.})
            if arm=='D':tmax=max(times)
            if arm=='R'and min(times)-tmax<100.:raise ValueError('insufficient gap')
            if arm=='R':data['gap']=round(min(times)-tmax,3)
        log.append(dict(star=star,**data))
        print(star,data['D_nights'],data['R_nights'],data['D_span'],data['R_span'],data['gap'])
    print(Counter(r['decision']for r in table),len(union('D')),len(union('R')))
    return log
def run():
    if (SP/'allocation.json').exists():raise FileExistsError
    rawt,old=times_only();t=optimize(rawt);log=summarize(t)
    write(SP/'overlap_dates.csv',old);write(SP/'allocation.csv.gz',t);write(SP/'allocation_counts.csv',log)
if __name__=='__main__':run()
