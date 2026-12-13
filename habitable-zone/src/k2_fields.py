"""Prepare static target and positive-control fields for the TESS test."""
from astrometric_field import *
from pathlib import Path
import math
TOP=Path(__file__).resolve().parents[1]
PAPER=TOP/'reports/epic212609826'
TIC=178927572
PRED=TOP/'k2/findings/secondary/212609826/combined/posterior.csv'
OBS={330621494:[46],197221381:[46],152701771:[46,91],443616612:[46],220029715:[91],281837575:[46]}
SCALES={330621494:(2.03,6770.),197221381:(1.68,5530.),152701771:(2.,6240.),443616612:(2.045,6650.),220029715:(2.2992,4917.),281837575:(1.698,11394.)}
def file_sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dist(ra,de,r):
    return math.hypot((float(r['ra'])-ra)*math.cos(math.radians(de)),float(r['dec'])-de)*3600.
def controls():
    cat=Path('refs/k2ext')
    rows=[]
    for name in ['controls','high']:
        p=cat/(name+'.csv');assert file_sha(p)==json.loads(p.with_suffix('.csv.meta').read_bytes())['sha256']
        rows.extend(csv.DictReader(p.open()))
    specs=[]
    for i,s in OBS.items():
        base,=[r for r in rows if r['tic_id']=='TIC '+str(i)and r['default_flag']=='1']
        name=base['pl_name']
        def conf(r):
            if not all(r[j]for j in ['pl_tranmid','pl_orbper','pl_orbpererr1']):return 1.e6
            return abs(float(r['pl_orbpererr1'])*(2457000+max(2565. if j==46 else 3788. for j in s)-float(r['pl_tranmid']))/float(r['pl_orbper']))+abs(float(r['pl_tranmiderr1']or .012))
        ep=min([r for r in rows if r['pl_name']==name],key=conf)
        hrs,depth=SCALES[i]
        specs.append(dict(tic=i,label=name,role='control',sectors=s,ra=float(base['ra']),dec=float(base['dec']),mag=float(base['sy_tmag']),
            period=float(ep['pl_orbper']),btjd=float(ep['pl_tranmid'])-2457000.,period_error=float(ep['pl_orbpererr1']),epoch_error=float(ep['pl_tranmiderr1']or .012),
            duration_hours=hrs,depth_ppm=depth,err_at_last_hours=conf(ep)*24.,ref=ep['pl_refname']))
    return specs
def info(x):
    tic=x['tic'];ra,de=x['ra'],x['dec']
    folder=PAPER/'fields'
    cols='source_id,ref_epoch,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe'
    sql=f"SELECT TOP 5000 {cols} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.052))"
    fn=folder/f'{tic}.csv'
    if fn.exists():
        assert file_sha(fn)==json.loads(fn.with_suffix('.csv.meta').read_text())['sha256']
        rows=list(csv.DictReader(fn.open()))
    else:
        rows=tap(str(tic),sql,folder)
    if not rows:
        url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'I/355/gaiadr3','-c':f'{ra} {de:+.8f}','-c.rs':'187','-out':'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BPmag,RPmag,BP-RP,RUWE','-out.max':'5000'})
        v=DEST/str(tic)/'I355.tsv'
        data=fetch(v,url)
        lines=[s for s in data.decode().splitlines()if s and not s.startswith('#')]
        assert lines[0].startswith('Source\tRA_ICRS')
        rows=[dict(zip(cols.split(','),[a[0],'2016.0',*a[1:]]))for a in ([z.strip()for z in s.split('\t')]for s in lines[3:])if len(a)==10]
        assert len(rows)>0
        with fn.open('w')as f:
            w=csv.DictWriter(f,fieldnames=cols.split(','),lineterminator='\n');w.writeheader();w.writerows(rows)
        meta=json.loads(v.with_suffix('.tsv.meta').read_text())
        meta['input_sha256']=meta.pop('sha256');meta['sha256']=file_sha(fn)
        meta['conversion']='Gaia DR3 via I/355. Normalize column names and assign reference year 2016.0.'
        fn.with_suffix('.csv.meta').write_text(json.dumps(meta,indent=2))
    if not rows:raise ValueError(tic)
    assert len(rows)<5000
    rank=sorted(rows,key=lambda r:dist(ra,de,r))
    rec=rank[0];d=dist(ra,de,rec)
    assert d<5. and abs(float(rec['phot_g_mean_mag'])-x['mag'])<2.5,(tic,d,rec['source_id'])
    if tic==TIC:assert rec['source_id']=='3623596635563322112'
    print(tic,x['label'],len(rows),rec['source_id'],round(d,2),round(dist(ra,de,rank[1]),2),flush=True)
    return dict(**x,field_sha256=file_sha(folder/(str(tic)+'.csv')),source_id=rec['source_id'],closest=dist(ra,de,rank[1]))
def make():
    targets=controls()
    targets.append(dict(tic=TIC,label='EPIC 212609826',role='reserved',sectors=[46,91],ra=199.6731173722,dec=-10.36739682,mag=14.6688))
    with ThreadPoolExecutor(1) as pool:records=list(pool.map(info,targets))
    (PAPER/'fields.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':make()
