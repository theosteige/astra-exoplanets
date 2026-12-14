"""Step one, registered exposure metadata only. No image URLs are used or saved."""
from tg_plan import *
from collections import Counter,defaultdict
from datetime import datetime,timezone
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,solar_system_ephemeris
from astropy import units as u, constants as c
from astropy.utils import iers
import numpy as np,sys,requests,time,os
R=Q/'timing';LCO='https://archive-api.lco.global/frames/'
ATTR='id observation_date exposure_time instrument_id telescope_id site_id target_name primary_optical_element reduction_level configuration_type proposal_id observation_id request_id'.split()
ALIASES=dict(observation_date='DATE_OBS',exposure_time='EXPTIME',instrument_id='INSTRUME',telescope_id='TELID',site_id='SITEID',target_name='OBJECT',primary_optical_element='FILTER',reduction_level='RLEVEL',configuration_type='OBSTYPE',proposal_id='PROPID',observation_id='BLKUID',request_id='REQNUM')
def page(a,b,k):
    path=R/f'p{k:04}.json.gz'
    if path.exists():return json.load(gzip.open(path))
    params={'covers':f'POINT({a} {b})','limit':100,'offset':100*k,'reduction_level':91,'configuration_type':'EXPOSE'}
    for i in range(4):
        try:
            stamp=datetime.now(timezone.utc).isoformat()
            r=requests.get(LCO,params=params,timeout=(9,45));r.raise_for_status()
            data=r.json()['results']
            rows=[]
            for x in data:
                row={v:x.get(v,x.get(ALIASES.get(v)))for v in ATTR}
                if not all(row[w]is not None for w in ATTR[:6]+['primary_optical_element','reduction_level','configuration_type']):
                    raise ValueError(('missing keys',[w for w in ATTR if row[w]is None],sorted(x)))
                if int(row['reduction_level'])!=91 or row['configuration_type']!='EXPOSE':raise ValueError('LCO type mismatch')
                rows.append(row)
            if len(rows)>100:raise ValueError('page overflow')
            d=dict(query=params,url=LCO,utc=stamp,full_api_sha256=hashlib.sha256(r.content).hexdigest(),rows=rows)
            path.write_bytes(gzip.compress(json.dumps(d,separators=(',',':'),sort_keys=True).encode(),mtime=0))
            return d
        except (requests.RequestException,ValueError)as e:
            if i==3 or isinstance(e,ValueError):raise
            time.sleep(1.5*2**i)
def collect(s):
    rows={};hist=[]
    for k in range(110):
        p=page(s['ra'],s['dec'],k)
        hist.append(dict(page=k,utc=p['utc'],response_sha256=p['full_api_sha256'],rows=len(p['rows']),projected_sha256=sha(R/f'p{k:04}.json.gz')))
        for r in p['rows']:
            if r['id']in rows and r!=rows[r['id']]:raise ValueError('conflicting duplicate ID')
            rows[r['id']]=r
        if k%5==0:print('LCO pages',k+1,len(rows),flush=True)
        if len(p['rows'])<100:break
    else:raise ValueError('too many pages')
    if not 2000<=len(rows)<8000:raise ValueError(('unexpected total',len(rows)))
    write_csv(R/'sources.csv',hist)
    write_csv(R/'frames.csv.gz',list(rows.values()))
    return list(rows.values())
def to_bjd(star,rows):
    iers.conf.auto_download=False
    dt=lambda s:datetime.fromisoformat(s.replace('Z','+00:00')).replace(tzinfo=timezone.utc)
    t=Time([dt(x['observation_date'])for x in rows],scale='utc')+np.array([float(x['exposure_time'])for x in rows])*u.s/2
    tau=(t.tdb.jd-2457389.)/365.25
    ra0,dec0,mu,nu=[float(star[q])for q in ['ra','dec','pmra','pmdec']]
    ra=np.deg2rad(ra0+tau*mu/3.6e6/math.cos(math.radians(dec0)));de=np.deg2rad(dec0+tau*nu/3.6e6)
    unit=np.array([np.cos(ra)*np.cos(de),np.sin(ra)*np.cos(de),np.sin(de)])
    with solar_system_ephemeris.set('builtin'):
        ep=get_body_barycentric('earth',t.tdb)
    corr=(np.sum(unit*ep.xyz,axis=0)/c.c).to_value(u.day)
    return t.tdb.jd+corr
def analyze(rows):
    star=next(r for r in csv_read(MT/'stars.csv')if r['tic']==T)
    dates=to_bjd(star,rows)
    tr=defaultdict(list);bary=[]
    for row,t in zip(rows,dates):
        key='|'.join(str(row[v])for v in ['site_id','telescope_id','instrument_id','primary_optical_element'])
        tr[key].append(float(t));bary.append(dict(frame_id=row['id'],series=key,mid_bjd_tdb=t))
    write_csv(R/'bary.csv.gz',bary)
    lo,hi=min(dates),max(dates);out=[];G=Counter()
    for epoch in csv_read(Q/'prediction.csv.gz'):
        tc=float(epoch['center_bjd_tdb']);sg=float(epoch['sigma_day']);h=float(epoch['fwhm_hr'])
        if not lo-1<=tc<=hi+1:continue
        for key,tt in tr.items():
            t=np.array(tt);mask=abs(t-tc)<=2.5*h/24.+2*sg
            if not np.any(mask):continue
            for j in range(-8,9):
                x=(t[mask]-tc-j*sg/4.)*24./h
                y=x[abs(x)<=.5];span=np.ptp(y)*h if len(y)else 0.
                left=np.sum((x<=-.65)&(x>=-2.5));right=np.sum((x>=.65)&(x<=2.5))
                good=bool(len(y)>=6 and span>=.45 and min(left,right)>=5)
                row=dict(**epoch,series=key,sigma_offset=j/4.,inside=len(y),span_hr=float(span),left=left,right=right,coverage=int(good))
                out.append(row)
                if good:G[(row['which'],row['phase'],row['cycle'])]+=1
    if out:write_csv(R/'coverage.csv.gz',out)
    primary=[v for v in out if v['which']=='MS00890'and v['phase']=='0.0']
    summary=dict(inputs=len(rows),by_stream=dict(Counter(r['series']for r in bary)),distinct_clocks=len(G),coverage=[dict(which=w,phase=p,cycle=n,passes=int(g))for(w,p,n),g in sorted(G.items())],primary_possible=sorted(set(int(r['cycle'])for r in primary if r['coverage'])),primary_entries=len(primary),primary_max_inside=max([int(r['inside'])for r in primary]or[0]),primary_max_flank=min([max([int(r[k])for r in primary]or[0])for k in ['left','right']]),primary_nominal=[v for v in primary if v['sigma_offset']==0.])
    (R/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item(),sort_keys=True)+'\n')
    print('frames',len(rows),'streams',len(tr),'viable',dict(G),'primary',summary['primary_possible'],'max_in',summary['primary_max_inside'],flush=True)
def main():
    if len(sys.argv)!=2:raise ValueError('supply pre-access remote digest')
    s=verify(sys.argv[1]);R.mkdir(exist_ok=True)
    f=R/'frames.csv.gz';rows=csv_read(f)if f.exists()else collect(s)
    analyze(rows)
if __name__=='__main__':main()
