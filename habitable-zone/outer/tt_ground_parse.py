"""Extract differential target photometry from locked ASCII attachments.
The broad fallback for anonymous columns is always a secondary diagnostic.
"""
from tt_ground_metadata import *
import astropy.units as au
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.utils import iers
iers.conf.auto_download=False
iers.conf.auto_max_age=None
def key(v):
    return re.sub(r'[^a-z0-9]','',v.lower())
def parse_time(k,col):
    m=re.fullmatch(r'(bjdtdb|tdbbjd|jdutc|utcjd|mjdutc|utcmjd|bjd|btjd)(2457000|2450000|2400000|24000005|24570000|24500000|2460000)?',k)
    if not m:return None
    rule,offset=m.groups()
    if rule=='btjd':offset=offset or'2457000'
    val=float(offset or 0.)
    if val>9.e6:val/=10.
    shift=2400000.5 if rule in ['mjdutc','utcmjd']else val
    med=np.nanmedian(col)
    if not 2456570.<=med+shift<=2461700.:return None
    return rule,col+shift
def time_correct(x,rule,tic):
    if rule in ('bjdtdb','tdbbjd','bjd','btjd'):return x
    z=next(r for r in read(V/'positions.csv')if r['tic']==tic)
    c=SkyCoord(float(z['ra']),float(z['dec']),unit=au.deg)
    t=Time(x,format='jd',scale='utc',location=EarthLocation.from_geocentric(0.,0.,0.,unit=au.m))
    return (t.tdb+t.light_travel_time(c,'barycentric',ephemeris='builtin')).jd
def parse(r,blob):
    b=blob.decode('utf-8-sig',errors='replace').replace('\x00','');lines=[q.rstrip('\r')for q in b.splitlines()if q.strip()]
    if not lines or len(lines)<6:raise ValueError('empty or short')
    raw=False
    for j,q in enumerate(lines[:80]):
        if re.search('bjd|jd[_ -]?utc|utc[_ -]?jd|btjd',q,re.I)and re.search('flux|rel[_ -]?f|relmag|target|relative|mag[_ -]?t1|norm[_ -]?f|dmag',q,re.I):break
    else:
        if r['fext']!='dat'or not re.search('bjd-flux-err',r['fname'],re.I):raise ValueError('no recognizable time+flux header')
        raw=True;j=-1;q='bjd flux err'
    sep=next((c for c in ['\t',',',';']if q.count(c)>=1),None)
    def tokens(s):return [v.strip().strip('"')for v in s.split(sep)]
    header=tokens(q.lstrip('#% '));keys=[key(v)for v in header]
    lines=[tokens(q)for q in lines[j+1:]if not q.lstrip().startswith(('#','%'))]
    count=Counter(len(v)for v in lines).most_common(1)[0][0]
    if count==len(keys)+1 and not raw:keys=['']+keys
    if count==len(keys)-1 and keys[0]=='':keys=keys[1:]
    if not raw and len(keys)!=count:raise ValueError('ambiguous column alignment')
    rows=[v for v in lines if len(v)==count];assert len(rows)>=4
    def column(k):
        return np.array([num(v[keys.index(k)])for v in rows])
    candidate=None
    timekeys=sorted(set(keys),key=lambda x:(0 if x.startswith(('bjdtdb','tdbbjd'))else 1 if 'utc'in x else 2,x))
    for k in timekeys:
        if 'jd'not in k:continue
        t=parse_time(k,column(k))
        if t is not None:
            rule,tt=t;candidate=k;break
    if candidate is None:raise ValueError('time scale or offset unrecognized')
    desired=['relfluxt1','relfluxt01','relativetargetflux','relflux','relativeflux','relf','normalizedflux','normalisedflux','normflux','fluxnorm','targetflux','flux','dmag','relmag','magt1']
    flux=next((x for x in desired if x in keys and keys.count(x)==1),None)
    if flux is None:raise ValueError('unidentified target flux')
    a=column(flux)
    if 'mag'in flux:a=10.**(-.4*(a-np.nanmedian(a)))
    ok=np.isfinite(tt+a)&(a>0.)
    if sum(ok)<8:raise ValueError('fewer than eight points')
    tt=time_correct(tt[ok],rule,r['tic']);order=np.argsort(tt);tt=tt[order];a=a[ok][order]
    t,index=np.unique(tt,return_index=True);f=a[index]
    if np.ptp(t)>.90:raise ValueError('multi-night or corrupt time axis')
    meta=dict(rule=rule,unambiguous=int(rule in ('bjdtdb','tdbbjd','jdutc','utcjd','mjdutc','utcmjd')),timekey=candidate,fluxkey=flux,n=len(t),start=float(t[0]),stop=float(t[-1]),raw_table=int(flux.startswith('relfluxt')and not raw),columns=count)
    return t,(f/np.median(f)-1.)*1.e6,meta
def selfcheck():
    r={'tic':'332477926','fext':'tbl'}
    for head in ['BJD_TDB','BJD_TDB-2450000','BJD','JD_UTC','MJD_UTC']:
        k=2450000. if '-'in head else 2400000.5 if head.startswith('M')else 0.
        blob=('\tLabel\t'+head+'\trel_flux_T1\tOther\n'+'\n'.join(f'{j}\tline {j}\t{2459600.+j/1440.-k}\t{1.+j/10000.}\t0'for j in range(85))).encode()
        t,y,m=parse(r,blob);assert len(t)==85 and abs(t[0]-2459600.)<.01 and 8050.<np.ptp(y)<8450.
        assert m['unambiguous']==(head!='BJD')
    print('parser verified')
if __name__=='__main__':selfcheck()
