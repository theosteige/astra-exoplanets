"""Metadata-only extension. All exposure paths restricted to opened 2 min visits."""
from tt_roster import *
import datetime as dt
from collections import defaultdict,Counter
import re
X=Path('tx')
EPICS={'211904757','211924657','212609826','212621588','212563850','247458708'}
def prior_guards():
    refs=['../k2/design/sample.csv','../k2/design/blocked/sample.csv']
    k2={q['epic']:q for p in refs for q in read(p)if q['epic']in EPICS};assert set(k2)==EPICS
    sources=[]
    for q in k2.values():sources.append(('active_epic',q['tid'],float(q['ra']),float(q['dec'])))
    for p,tag,a,d in [('../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','kepler','ra','dec'),('../survey/hybrid/stars.csv.gz','hybrid','ra16','dec16'),('../survey/stars.csv','survey','ra16','dec16'),('../ffi/cohort.csv','ffi','ra','dec'),('../ffi2/roster.csv','ffi2','ra','dec')]:
        refs.append(p);rows=gzrows(p)if p.endswith('.gz')else read(p)
        for q in rows:
            sources.append((tag,q.get('tic')or q.get('KIC')or q['source_id'],num(q[a]),num(q[d])))
    d={p:sha(p)for p in refs};return sources,d
def nearby(stars,sources):
    area=defaultdict(list)
    for tag,t,ra,dec in sources:
        if not math.isfinite(ra+dec):continue
        area[int(math.floor(dec))].append((tag,t,ra,dec))
    out=[]
    for tid,x in stars.items():
        ra,de=num(x['ra']),num(x['dec']);j=int(math.floor(de))
        for i in range(j-1,j+2):
            for k,t,r,d in area[i]:
                if abs(de-d)>.089:continue
                sep=math.hypot(math.remainder(r-ra,360.)*math.cos(.5*(d+de)*math.pi/180.),de-d)*3600.
                if sep<300.:out.append(dict(tic=tid,group=k,other=t,sep=sep))
    return out
def opened(stars):
    rows={};bad=set()
    for p in ['split.csv','deeper/downloads.csv','late/downloads.csv','kbridge/tess.csv']:
        for r in read(p):
            t=r['tic'];k=t,r['sector']
            if t not in stars:continue
            if r['role']in ['test','reserve','holdout']:bad.add(k)
            if p=='kbridge/tess.csv' or r['role']!='discovery' or r['discovery']!='True' or r['method']!='2min':continue
            if not r['file'].endswith('-s_lc.fits'):continue
            if k in rows:assert rows[k]['file']==r['file']
            rows[k]=r
    out=defaultdict(list)
    for (t,sec),r in rows.items():
        if (t,sec)in bad:continue
        loc=[Path(x)/t/(sec.zfill(3)+'.npz')for x in ['observations','deeper/native','late/native']]+[H/'data/lc'/t/(sec.zfill(3)+'.npz')]
        source=next((f for f in loc if f.is_file()and f.with_suffix('.json').is_file()),None)
        if source is None:continue
        meta=source.with_suffix('.json');v=json.loads(meta.read_bytes());pr='TICID'in v
        if pr:
            if (str(v['TICID']),str(v['SECTOR']))!=(t,sec)or r['was_used']!='True':continue
            url,ds,h=v['archive_url'],v['archive_sha256'],v['extracted_sha256'];c=v.get('CROWDSAP');noise=num(v.get('CDPP2_0'))*math.sqrt(60.)
        else:
            if (str(v['tic']),str(v['sector']),v['method'])!=(t,sec,'2min'):continue
            url,ds,h=v['url'],v['sha256'],v['extracted_sha'];c=v.get('crowd');noise=math.nan
        if not url.endswith('/'+r['file'])or len(ds)!=64 or len(h)!=64:continue
        if not 100.<noise<1.e5:noise=max(320.,920.*10**(.225*(num(stars[t]['tmag'])-10.)))
        start=dt.datetime.strptime(r['file'][4:17],'%Y%j%H%M%S').replace(tzinfo=dt.timezone.utc).timestamp()/86400.+2440587.5
        out[t].append(dict(tic=t,sector=sec,origin='previous'if pr else'outer',cache=str(source.relative_to(H)if pr else source),archive_url=url,archive_sha256=ds,extracted_sha256=h,crowd=c or 1.,sigma_ppm=noise,start=start,role='discovery',was_used=r['was_used'],method='2min'))
    return out
def rank():
    x={z['tic']:z for z in read('target_list.csv')+read('late/stars.csv')if not z['name'].lower().startswith(('kepler-','koi-'))}
    for r in read(V/'stars.csv'):x.pop(r['tic'],None)
    vals,guards=prior_guards();hits=nearby(x,vals)
    if hits:write(X/'overlap.csv',hits)
    skip={r['tic']for r in hits}|{t for tag,t,_,_ in vals if tag=='active_epic'}
    stars={t:q for t,q in x.items()if t not in skip}
    visit=opened(stars);objects=catalogs(stars);ranklist=[]
    for t,z in stars.items():
        vv=visit[t]
        if len(vv)<2:continue
        cols='p_in p_gh p_max p_out mass rad tmag'.split()
        pin,pgh,pmax,pout,mass,rad,tmag=[num(z[k])for k in cols]
        for r in objects[t]:
            p,e,d,h=[r[k]for k in ['period','epoch_bjd','depth_ppm','hours']]
            if not (160.<=d<65000. and p>.38):continue
            modes=[]
            for j,k in [(2,1),(3,2),(4,3),(5,4),(6,5),(3,1),(5,3),(5,2),(7,3),(7,4),(4,1),(5,1)]:
                for inside in [False,True]:
                    target=p*(k/j if inside else j/k)
                    if pin*.94<target<pout*1.06 and target<225.:modes.append((j-k,j,k,inside,target))
            if not modes:continue
            best=min(modes,key=lambda v:(v[0],v[3],v[1]))
            nset=set()
            for a in vv:
                nset.update(range(math.ceil((a['start']+.2-e)/p),1+math.floor((a['start']+25.8-e)/p)))
            if len(nset)<3:continue
            noise=sorted(v['sigma_ppm']for v in vv)[len(vv)//2]
            ing=max(2.,60.*h*math.sqrt(d*1.e-6))
            sig=math.hypot(.35,(noise/d)*math.sqrt(ing));snr=d/noise*math.sqrt(30.*h)
            if snr<2.15:continue
            rv=1440.*p*3./(mass*332946.)
            scale=rv*math.sqrt(.5*len(nset))/sig
            quality=scale*min(1.,snr/8.)*min(1.,len(nset)/10.)*[1.,1.,.3,.08,.03][best[0]]
            name=('inner'if best[3]else'outer')+f'_{best[1]}to{best[2]}'
            ranklist.append(dict(**r,best=name,order=best[0],hz_period=best[-1],ratios=' '.join(str(round(v[-1],5))for v in modes),score=quality,nominal=len(nset),baseline=(max(nset)-min(nset))*p,snr=snr,minute=sig,rad=rad,mass=mass,rv3=rv,pin=pin,pout=pout,nsec=len(vv),multiple=len(objects[t])))
    ranklist.sort(key=lambda r:-r['score'])
    write(X/'rank.csv',ranklist)
    print('stars',len(stars),'with visits',len(visit),'clocks',len(ranklist),'guard',Counter(r['group']for r in hits))
    for r in ranklist[:18]:
        print(r['tic'],r['name'],r['best'],round(r['period'],2),round(r['hz_period'],2),round(r['snr'],1),round(r['minute'],2),r['nominal'],r['nsec'])
    (X/'guard.json').write_text(json.dumps(dict(sources=guards,active=sorted(EPICS),excluded=len(skip)),sort_keys=True,indent=2)+'\n')
    return ranklist,objects,stars,visit
if __name__=='__main__':rank()
