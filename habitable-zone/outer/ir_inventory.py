"""Metadata-only comparison of cool host positions with complete Spitzer and JWST TSO logs."""
from ir_check import I,RA,DEC,TIC,EPIC,now,sha
from ir_jwst import get
from ir_spitzer import observing_logs
from kb_inventory import read,digest,periods,num
from ch_inventory import sep
from pathlib import Path
import csv,collections,datetime,gzip,io,json,math,os,re
from collections import Counter,defaultdict
CUT=61388. # 2026-12-14 00:00 UTC, verified against standard MJD origin at runtime
CATS=['kbridge/stars.csv','cheops/hosts.csv','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../ffi2/roster.csv','../k2/design/sample.csv','../k2/design/external/sample.csv','../k2/design/blocked/sample.csv','../astra-exoplanets/habitable-zone/kepler/roster.csv.gz']
def mjd(utc):
    return (datetime.datetime.fromisoformat(utc)-datetime.datetime(1858,11,17)).total_seconds()/86400.
def save(n,d,cols=None):
    with (I/n).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=cols or list(d[0]));w.writeheader();w.writerows(d)
def hosts():
    hs={}
    for h in read('target_list.csv'):
        hs[h['tic']]={**{k:h[k]for k in 'tic name source ra dec tmag rad mass teff p_in p_gh p_max p_out tau'.split()},'old_tess':h['primary'],'gaia':''}
    for h in read(Path(os.environ['HIST'])/'results/ps_compact.csv'):
        t=h['tic']
        if not t:continue
        if t in hs:
            hs[t]['gaia']=h['gaia_dr3_id']
            if h['tran_flag']=='1':hs[t].update(name=h['hostname'],source='transit')
            continue
        a,b,m,te,r,mag=[num(h[k])for k in 'ra dec st_mass st_teff st_rad sy_tmag'.split()]
        if not(2350.<=te<=5100. and .075<=r<=.92 and math.isfinite(a+b)):continue
        if not .065<=m<=1.2:m=r
        pin,gh,mx,po=periods(te,r,m)
        if pin>=210.:continue
        hs[t]=dict(tic=t,name=h['hostname'],source='transit'if h['tran_flag']=='1'else'rv',ra=a,dec=b,tmag=mag,rad=r,mass=m,teff=te,p_in=pin,p_gh=gh,p_max=mx,p_out=po,tau=.0756*r*m**(-1./3.),gaia=h['gaia_dr3_id'],old_tess='')
    return hs
def coord(x,y):
    h,m,s=map(float,x.split(':'));d,n,q=map(float,y.lstrip('+-').split(':'))
    return 15.*(h+m/60.+s/3600.),(-1. if y[0]=='-'else 1.)*(d+n/60.+q/3600.)
def spitzer():
    observing_logs();ex=set();allr={};bad=Counter()
    for name,extra,n0 in [('extrasolarplanets',0,30),('spitzer_obslog',31,42)]:
        a=gzip.decompress((I/(name+'.txt.gz')).read_bytes()).decode('latin-1').splitlines()[n0:]
        for row in a:
            if not row.strip():continue
            fields=row[53+extra:].split(maxsplit=6)
            if len(fields)<6 or not fields[1].startswith('irac'):continue
            try:
                pid,mode,minutes,date,ut,key=fields[:6]
                ra,dec=coord(row[26:37],row[39:51]);start=mjd(date+' '+ut);end=start+float(minutes)/1440.
                if not key.isdigit()or not pid.isdigit():raise ValueError('malformed')
            except Exception as err:
                bad[(name,type(err).__name__)]+=1;continue
            if not extra:ex.add(key)
            allr[key]=dict(origin='Spitzer',visit=key,program=pid,target=row[:26].strip(),ra=ra,dec=dec,start=start,end=end,span_hr=(end-start)*24.,mode=mode,files='',mb='',exolog=int(key in ex))
    print('Spitzer log',len(allr),'exoplanet tag',len(ex),'invalid coordinates or format',dict(bad),flush=True)
    return list(allr.values())
def merge(rows):
    prev=hours=0.
    for start,end in sorted(rows):
        hours+=max(0.,end-max(start,prev));prev=max(prev,end)
    return hours*24.
def jwst():
    groups=defaultdict(list);allr=[];n0=0
    for inst in ('Nirspec','Niriss','Nircam','Miri'):
        for x in get(inst):
            n0+=1
            if not (x['filename'].endswith('_x1dints.fits')and x['productLevel']=='2b'and num(x['publicReleaseDate_mjd'])<=CUT):continue
            if not all(math.isfinite(num(x[k]))for k in ['targ_ra','targ_dec','expstart','expend']):continue
            groups[(inst,x['visit_id'])].append(x)
    for (inst,v),rows in groups.items():
        x=rows[0];t=[(r['expstart'],r['expend'])for r in rows]
        allr.append(dict(origin='JWST',visit=v,program=x['program'],target=x['targname'],ra=x['targ_ra'],dec=x['targ_dec'],start=min(a for a,b in t),end=max(b for a,b in t),span_hr=merge(t),mode=x['exp_type'],files=len(rows),mb=sum(num(r['fileSize']) for r in rows)/1.e6,exolog=''))
    print('JWST TSO metadata',n0,len(allr),'level-2b extracted spectral visits released',flush=True)
    return allr
def sky(hs):
    bins=defaultdict(list)
    for t,h in hs.items():bins[math.floor(float(h['dec']))].append(t)
    def search(a,b,radius):
        found=[]
        for j in (-1,0,1):
            for t in bins[math.floor(b)+j]:
                h=hs[t];s=sep(a,b,float(h['ra']),float(h['dec']))
                if s<=radius:found.append((s,t))
        return sorted(found)
    return search
def guard(hs):
    search=sky(hs);why=defaultdict(set);over=[]
    for fn in CATS:
        with (gzip.open(fn,'rt')if fn.endswith('.gz')else open(fn))as f:
            for r in csv.DictReader(f):
                ra=num(r.get('ra16'),r.get('ra'),r.get('_RA'));dec=num(r.get('dec16'),r.get('dec'),r.get('_DE'))
                if not math.isfinite(ra+dec):continue
                for d,t in search(ra,dec,300.+.027*math.hypot(num(r.get('pmra'),'0'),num(r.get('pmdec'),'0'))):
                    key=r.get('epic')or r.get('tic')or r.get('source_id')or r.get('KIC')
                    why[t].add(fn)
                    over.append(dict(tic=t,name=hs[t]['name'],catalog=fn,other_id=key,sep=d))
    return why,over
def run():
    global CUT
    CUT=mjd('2026-12-14 00:00:00')
    assert not(I/'allocation.json').exists()
    hs=hosts();print('hosts',len(hs),CUT,flush=True);search=sky(hs);found=defaultdict(list);invest=[];amb=[]
    sp=spitzer();jw=jwst()
    epi=[]
    for x in sp+jw:
        a,b=x['ra'],x['dec'];d0=sep(a,b,RA,DEC)
        if d0<=900.:epi.append(dict(sep=d0,**x))
        if x['span_hr']<.5:continue
        z=search(a,b,135.)
        if len(z)>1:amb.extend(dict(tic=t,sep=d,**x)for d,t in z);continue
        if len(z)==1:
            d,t=z[0];found[t].append(dict(tic=t,sep=d,**x))
    guard0={t:hs[t]for t in found};why,over=guard(guard0)
    for t,records in found.items():
        h=hs[t];q={}
        for src in ('JWST','Spitzer'):
            v=[r for r in records if r['origin']==src]
            q.update({src+'_visits':len(v),src+'_hours':merge((r['start'],r['end'])for r in v),src+'_files':sum(int(r['files']or 0)for r in v),src+'_mb':sum(float(r['mb']or 0.)for r in v)})
        span=(q['JWST_hours']+q['Spitzer_hours'])/24.
        invest.append(dict(**h,**q,ratio=span/float(h['p_in']),excluded=' '.join(sorted(why[t])),targets='|'.join(sorted({str(x['target'])for x in records}))))
    invest.sort(key=lambda h:-h['ratio'])
    save('observed.csv',invest);save('visits.csv',[x for h in invest for x in found[h['tic']]]);save('overlap.csv',over)
    save('ambiguous.csv',amb,cols=list(next(iter(found.values()))[0]));save('epic_neighbors.csv',sorted(epi,key=lambda x:x['sep']))
    print('hosts',len(hs),'IR',len(invest),'clear',sum(not h['excluded']for h in invest),'ambiguous',len(amb),flush=True)
    for name,rows in [('all',invest),('clear',[h for h in invest if not h['excluded']])]:
        print(name,flush=True)
        for h in rows[:13]:print(h['tic'],h['name'],round(float(h['p_in']),1),h['JWST_visits'],round(h['JWST_hours'],1),round(h['JWST_mb'],1),h['Spitzer_visits'],round(h['Spitzer_hours'],1),round(h['ratio'],2),h['old_tess'],h['excluded'][:19],flush=True)
    sources=dict(utc=now(),mjd=CUT,hosts=len(hs),spitzer=len(sp),jwst=len(jw),found=len(found),matched=sum(len(v)for v in found.values()),catalogs={f:digest(f)for f in CATS+['target_list.csv']})
    (I/'matched.json').write_text(json.dumps(sources,indent=2)+'\n')
if __name__=='__main__':run()
