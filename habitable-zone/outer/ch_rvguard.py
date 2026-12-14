"""RV exposure allocation. Read only IDs, sky coordinates, time, instrument and prior coverage records."""
import os,hashlib,json,math,csv,re
import pandas as pd
import numpy as np
from pathlib import Path
from ch_inventory import C,read,digest,now
from ch_modes import TARGETS
from ch_series import star
R=C/'rv';A=Path('../rv_coord');B=Path('../rv_neon')
def save(name,arr):
    with (R/name).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(arr[0]));w.writeheader();w.writerows(arr)
def match(a,b,x,y):
    return 3600.*np.hypot((a-x)*np.cos(np.radians(y)),b-y)
def matches(f,t,ra,dec):
    h=star(t);d=match(f[ra],f[dec],h.ra,h.dec)
    return f[d<100].copy()
def build():
    if (R/'freeze.json').exists():raise ValueError('locked')
    hist=Path(os.environ['HIST'])
    hdr=hist/'data/rv';inputs={}
    rows=[];provenance=[];seen=[]
    for key,root,p,cols in [
        ('esp',A,'data/eso_p3_espresso_meta.parquet',['target_name','s_ra','s_dec','t_min','t_exptime','obs_publisher_did']),
        ('hp',A,'data/eso_p3_harps_post2017_meta.parquet',['target_name','s_ra','s_dec','t_min','t_exptime','obs_publisher_did']),
        ('dace',A,'data/dace_espresso_all_meta.parquet',['target_name','ra_deg','dec_deg','obs_start_mjd','spectrum_id','file_rootname']),
        ('clsmeta',A,'data/talor19_hires_stars_meta.parquet',['Name','ra','dec','Nobs']),
        ('stars',hdr,'stars.parquet',['name','ra','dec','survey','CPS','nrv']),
        ('h_old',hdr,'harps.parquet',['main_id_simbad','ra_simbad','dec_simbad','drs_bjd','mjd_obs','adp_dpid','drs_mask']),
        ('hires',hdr,'cls6.parquet',['CPS','BJD','Inst','ObID'])]:
        v=pd.read_parquet(root/p,columns=cols);inputs[key]=dict(path=p,sha256=digest(root/p),columns=cols)
        if key=='hires':
            hires=v[v.CPS=='hip19165'].copy()
            continue
        a,b={'esp':('s_ra','s_dec'),'hp':('s_ra','s_dec'),'dace':('ra_deg','dec_deg'),'clsmeta':('ra','dec'),'stars':('ra','dec'),'h_old':('ra_simbad','dec_simbad')}[key]
        for t in TARGETS:
            d=matches(v,t,a,b)
            if len(d):
                name={ 'stars':'name','h_old':'main_id_simbad','clsmeta':'Name'}.get(key,'target_name')
                seen.append(dict(dataset=key,tic=t,n=len(d),names=sorted(set(d[name].astype(str)))))
            if key=='esp'and t==406941612:esp=d
            elif key=='hp'and t==406941612:hp=d
            elif key=='dace'and t==406941612:dace=d
            elif key=='h_old'and t==406941612:h_old=d
            elif key=='h_old'and t==178351350:h_gj=d
    assert (len(esp),len(hp),len(dace),len(h_old),len(h_gj),len(hires))==(33,27,24,22,44,47)
    dups={float(v.obs_start_mjd):str(v.spectrum_id)for v in dace.itertuples()}
    assert set(dups)<=set(esp.t_min)
    assert set(h_old.adp_dpid)=={v.split('?')[-1]for v in hp.obs_publisher_did if v.split('?')[-1]in set(h_old.adp_dpid)}or set(np.round(h_old.mjd_obs,5))<=set(np.round(hp.t_min,5))
    # Published timestamps are read without velocity or diagnostic columns.
    for ds,f in [('ESPRESSO',esp),('HARPS',hp)]:
        x=np.array([float(a)for a in json.loads((R/(ds+'_times.json')).read_bytes())['data'][3:]])
        tt=f.t_min.to_numpy()+2400000.5+f.t_exptime.to_numpy()/172800.
        close=abs(tt[:,None]-x[None,:]);ix=close.argmin(axis=1)
        yes=close.min(axis=1)<.0075
        assert yes.sum()==len(x)and len(set(ix[yes]))==len(x)
        for j,r in enumerate(f.itertuples()):
            k=r.obs_publisher_did.split('?')[-1]
            prev=np.min(abs(h_old.mjd_obs-float(r.t_min)))<.0001 if ds=='HARPS'else False
            role='previous'if prev else'primary'if ds=='ESPRESSO'else'additional'
            rows.append(dict(tic=406941612,archive=ds,role=role,object=r.target_name,mid_bjd_tdb=('%.6f'%x[ix[j]])if yes[j]else'',mjd_start=r.t_min,seconds=r.t_exptime,ra=r.s_ra,dec=r.s_dec,id=k,dace_id=dups.get(float(r.t_min),''),group=ds))
    for r in h_gj.itertuples():
        rows.append(dict(tic=178351350,archive='HARPS_br',role='supplement',object=r.main_id_simbad,mid_bjd_tdb=r.drs_bjd,mjd_start=r.mjd_obs,seconds='',ra=r.ra_simbad,dec=r.dec_simbad,id=r.adp_dpid,dace_id='',group='HARPS_'+r.drs_mask))
    for r in hires.itertuples():
        rows.append(dict(tic=178351350,archive='CLS_br',role='supplement',object=r.CPS,mid_bjd_tdb=r.BJD,mjd_start='',seconds='',ra='',dec='',id=r.ObID,dace_id='',group='HIRES_'+r.Inst))
    assert len(rows)==151 and len({(r['archive'],r['id']) for r in rows})==len(rows)
    assert all((r['role']=='additional')==(r['archive']=='HARPS'and not r['mid_bjd_tdb'])for r in rows)
    save('exposures.csv',sorted(rows,key=lambda r:(r['tic'],r['archive'],str(r['id']))))
    # Search coverage and role records by original and alternate identifiers. Avoid data columns.
    aliases=['406941612','178351350','LTT6063','L 20-1','TOI-912','GJ 160.2','GJ 9144','BD-21 784','LHS 1628','HIP19165','NLTT12573','CPD-21 472']
    norm=lambda s:re.sub('[^a-zA-Z0-9]','',s).lower()
    hits=[];paths=[]
    for base in [A,B]:
        for sub in ['predictions','reports','locks']:
            for p in sorted((base/sub).glob('*')):
                if not p.is_file() or p.suffix not in ('.json','.csv'):continue
                paths.append((str(p),digest(p)))
                if p.suffix=='.csv':
                    with p.open(encoding='utf-8-sig')as f:
                        for x in csv.DictReader(f):
                            a={k:v for k,v in x.items() if k and v and k.lower()in ('tic','tid','target','target_name','name','id','main_id','harps_main_id','eso_target','target_catname','cps','hip','gj')}
                            names=[y for y in aliases if norm(y)in {norm(v)for v in a.values()}]
                            if names:hits.append((str(p),names))
                else:
                    raw=p.read_text()
                    words={norm(v)for v in re.findall(r'"([^"\n]+)"',raw)}
                    names=[v for v in aliases if norm(v) in words or (v.isdigit()and v in raw)]
                    if names:hits.append((str(p),names))
        for p in sorted((base/'data').rglob('*')):
            if p.is_file()and any(norm(y)in norm(p.name) for y in aliases):hits.append((str(p),['filename']))
    for p in [hist/'results/rv_targets.csv',hist/'results/rv_search/later_eso.csv',hist/'results/rv_search/bank_map.csv',hist/'results/rv_search/coverage.csv']:
        paths.append((str(p.relative_to(hist)),digest(p)))
        for v in read(p):
            if v.get('tic')in ('178351350','406941612'):hits.append((str(p.relative_to(hist)),['tic']))
    for f in ['harps_full.csv.gz.json','cls6.tsv.gz.json']:
        a=json.loads((hdr/f).read_bytes());provenance.append({k:a.get(k)for k in ('url','sha256','size')})
    details=dict(utc=now(),aliases=aliases,scanned=paths,seen=seen,hits=hits,inputs=inputs,bulk_source=provenance,
      rule='All 24 DACE rows match an ESO ESPRESSO time exactly. The 22 older HARPS TOI-912 rows were already searched and cannot support a blind claim. GJ 160.2 HARPS/CLS were in previously downloaded bulk tables and are conservatively supplementary only.')
    (R/'guard.json').write_text(json.dumps(details,indent=2,sort_keys=True)+'\n')
    print(len(rows),hits)
if __name__=='__main__':build()
