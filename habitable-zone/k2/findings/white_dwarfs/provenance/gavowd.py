"""Catalog screen of repeat K2 WD-program targets. No campaign products or time-series columns."""
from pathlib import Path
import csv,io,json,requests,gzip,math,hashlib,shutil,datetime,time
R=Path('tmp/wd')
s=[x for x in csv.DictReader((R/'repeated.csv').open())if int(x['count'])>=2]
sup={r['epic']:r for r in csv.DictReader(gzip.open('design/host_inventory/c19_supplement.csv.gz','rt'))}
for q in s:
    if not q['ra']:
        r=sup[q['epic']]
        q.update(ra=r['ra'],dec=r['dec'],mag=r['kp'])
assert len(s)==45
rows=[];rec=[]
for j in (0,15,30):
    part=s[j:j+15]
    cols='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe'
    cond="1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.7f,%.7f,%.10f))"
    lab=' OR '.join(cond%(float(q['ra']),float(q['dec']),.0111111111)for q in part)
    args=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='SELECT TOP 10000 '+cols+' FROM gaia.dr3lite WHERE '+lab)
    dst=R/f'dr3_{j}.csv'
    if not dst.exists():
        assert shutil.disk_usage('.').free>12.25*2**30
        raw=requests.get('https://dc.g-vo.org/tap/sync',params=args,timeout=(10,35))
        raw.raise_for_status();b=raw.content
        if b.decode().splitlines()[0].lower()!=cols:raise ValueError(b[:100])
        dst.write_bytes(b);dst.with_suffix('.json').write_text(json.dumps(dict(url=raw.url,sha256=hashlib.sha256(b).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n')
    f=list(csv.DictReader(dst.open()))
    print('group',j,len(f),flush=True)
    for q in part:
        a,b=float(q['ra']),float(q['dec'])
        def pt(r):
            d=math.cos(math.radians(b))
            return math.hypot(3600*d*(float(r['ra'])-a)-.016*float(r['pmra']or 0.),3600*(float(r['dec'])-b)-.016*float(r['pmdec']or 0.))
        v=min(f,key=pt)
        a0=pt(v)
        try:
            plx=float(v['parallax']);mg=float(v['phot_g_mean_mag'])+5.*math.log10(plx/100.)
            col=float(v['phot_bp_mean_mag'])-float(v['phot_rp_mean_mag'])
        except (ValueError,TypeError):plx=mg=col=float('nan')
        z=dict(**q,id=v['source_id'],pmatch=a0,plx=plx,Mg=mg,bprp=col,G=v['phot_g_mean_mag'],ruwe=v['ruwe'])
        rows.append(z)
    time.sleep(.25)
with (R/'dr3.csv').open('w')as f:
    out=csv.DictWriter(f,fieldnames=rows[0].keys());out.writeheader();out.writerows(rows)
print('all',len(rows),'good',sum(q['pmatch']<3 for q in rows),'wdlike',sum(q['Mg']>10 and q['pmatch']<3 for q in rows))
for q in rows:
    if q['Mg']>10 and .15<q['bprp']<2. and q['pmatch']<3:print(q['epic'],q['id'],q['G'],round(q['bprp'],2),round(q['Mg'],1),q['sc'])
