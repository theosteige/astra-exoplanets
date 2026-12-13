"""Catalog-only search for nonoverlapping CHEOPS visits. No per-cadence data retrieved."""
from pathlib import Path
import csv,collections,gzip,math,os,hashlib,json
from kb_inventory import read,digest,now,periods,num
C=Path('cheops');D=Path('kbridge/metadata')
def write(name,rows):
    with (C/name).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def catalog():
    p=D/'cheops_visits.json.gz'
    assert digest(p)==json.loads((D/'cheops_source.json').read_bytes())['subset_sha256']
    data=json.loads(gzip.decompress(p.read_bytes()))
    n=len(data['visit_id']);assert n==9047
    return [{k:v[i]for k,v in data.items()}for i in range(n)]
def sep(ra,dec,a,b):
    return 3600*math.hypot(math.remainder(ra-a,360)*math.cos(math.radians((b+dec)*.5)),dec-b)
def match():
    assert not (C/"allocation.json").exists()
    rows=catalog();valid=[x for x in rows if x['status_published']and x['db_lc_available']]
    hosts={r['tic']:r for r in read('target_list.csv')}
    prev=Path(os.environ['HIST'])/'results/ps_compact.csv'
    pos=collections.defaultdict(list)
    for r in read(prev):
        t=r['tic']
        if not t or t in hosts or r.get('tran_flag')!='1' and not num(r['pl_orbper'])<100.:continue
        te,rad,mass=num(r['st_teff']),num(r['st_rad']),num(r['st_mass'])
        ra,dec=num(r['ra']),num(r['dec']);tm=num(r['sy_tmag'])
        if not (2500<=te<=4900 and .08<=rad<=.86 and math.isfinite(ra+dec+tm)):continue
        if not .07<=mass<1.:mass=rad
        p=periods(te,rad,mass)
        if p[0]>=150.:continue
        hosts[t]=dict(tic=t,name=r['hostname'],source='transiting'if r['tran_flag']=='1' else'rv',ra=ra,dec=dec,rad=rad,teff=te,mass=mass,tmag=tm,p_in=p[0],p_gh=p[1],p_max=p[2],p_out=p[3],tau=.0756*rad*mass**(-1./3.),searched='',primary='additional')
    for t,h in hosts.items():pos[math.floor(float(h['dec']))].append(t)
    sent=set();vis=collections.defaultdict(dict);ambiguous=[]
    for x in valid:
        ra,dec=x['ra_deg'],x['dec_deg'];matches=[]
        for j in (-1,0,1):
            for t in pos[math.floor(dec)+j]:
                h=hosts[t];dist=sep(ra,dec,float(h['ra']),float(h['dec']))
                if dist<45.:matches.append((dist,t))
        if len(matches)>1:ambiguous.extend((t,x['visit_id'])for d,t in matches);continue
        if not matches:continue
        dist,t=matches[0];key=x['file_key'].rsplit('_V',1)[0]
        if key in vis[t]and x['file_key']<vis[t][key]['file_key']:continue
        vis[t][key]=dict(tic=t,dist_arcsec=dist,**x)
    why=collections.defaultdict(set);over=[]
    for t,i in ambiguous:why[t].add('ambiguous')
    for f in ['prospective/clocks.csv','deeper/prospective/clocks.csv','speculoos/clocks.csv','late/prospective/clocks.csv']:
        for x in read(f):why[x['tic']].add('earlier_test')
    for t in vis:
        if 'HIP 8152'in hosts[t]['name'] or 'TOI-266 'in hosts[t]['name']:why[t].add('prior_cheops')
    files=['kbridge/stars.csv','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv','../k2/design/sample.csv','../k2/design/external/sample.csv','../k2/design/blocked/sample.csv','../astra-exoplanets/habitable-zone/kepler/roster.csv.gz']
    bins=collections.defaultdict(list)
    for t in vis:bins[math.floor(float(hosts[t]['dec']))].append(t)
    for fn in files:
        with (gzip.open(fn,'rt')if fn.endswith('.gz')else open(fn))as f:
            for r in csv.DictReader(f):
                ra=num(r.get('ra16'),r.get('ra'),r.get('_RA'));dec=num(r.get('dec16'),r.get('dec'),r.get('_DE'))
                if not math.isfinite(ra+dec):continue
                for j in (-1,0,1):
                    for t in bins[math.floor(dec)+j]:
                        h=hosts[t];d=sep(ra,dec,float(h['ra']),float(h['dec']))
                        if d>=140.+.027*math.hypot(num(r.get('pmra'),'0'),num(r.get('pmdec'),'0')):continue
                        key=r.get('epic')or r.get('tic') or r.get('source_id')or r.get('KIC')
                        why[t].add(fn)
                        over.append(dict(tic=t,name=h['name'],catalog=fn,other_id=key,sep=d))
    rows=[];allvis=[]
    for t,d in vis.items():
        h=hosts[t];v=sorted(d.values(),key=lambda x:x['bjd_start'])
        full=0.;prev=0.
        for x in v:
            full+=max(0.,x['bjd_end']-max(x['bjd_start'],prev));prev=max(prev,x['bjd_end'])
        # No schedule can be used to count overlapping versions twice.
        allvis.extend(v)
        rows.append(dict(**{k:h[k]for k in ['tic','name','source','ra','dec','tmag','rad','mass','teff','p_in','p_gh','p_max','p_out','tau','primary']},
                         obs_names='|'.join(sorted({x['obj_id_catname']for x in v})),unique_visits=len(v),span_hr=full*24.,frac=full/float(h['p_in']),excluded=' '.join(sorted(why[t]))))
    rows.sort(key=lambda x:-x['frac']);write('matched.csv',rows);write('unique.csv',allvis);write('overlap.csv',over)
    plan=dict(utc=now(),archives={f:digest(f)for f in files},catalog=json.loads((D/'cheops_source.json').read_bytes()),hosts=len(rows),visits=len(allvis),unblocked=sum(not x['excluded']for x in rows),hours=sum(x['span_hr']for x in rows if not x['excluded']))
    (C/'source.json').write_text(json.dumps(plan,sort_keys=True,indent=2)+'\n')
    print({k:v for k,v in plan.items()if k not in ['archives','catalog']})
    for x in [x for x in rows if not x['excluded']][:28]:print(x['tic'],x['name'],x['source'],x['obs_names'],x['unique_visits'],round(x['span_hr'],1),round(float(x['p_in']),1),round(x['frac'],3))
if __name__=='__main__':match()
