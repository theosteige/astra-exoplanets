"""Teegarden independent campaign, step one. No external observation times needed."""
from pathlib import Path
from datetime import datetime,timezone
import csv,json,hashlib,gzip,io,math
Q=Path('teeg');F=Q/'lock.json'
T='257870150';MT=Path('mt')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def csv_read(p):
    with (gzip.open(p,'rt')if Path(p).suffix=='.gz'else open(p))as f:return list(csv.DictReader(f))
def write_csv(p,rows):
    o=io.StringIO(newline='');w=csv.DictWriter(o,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    b=o.getvalue().encode();Path(p).write_bytes(gzip.compress(b,mtime=0)if str(p).endswith('.gz')else b)
def clock(r,phase=0.):
    t,p,h,c0,c1,c2,j=[float(r[k])for k in ['epoch_bjd','period','hour','v00','v01','v11','jitter_min']]
    start,stop=2451544.,2462503.
    for n in range(math.ceil((start-t)/p-phase),math.floor((stop-t)/p-phase)+1):
        k=n+phase
        sig=math.sqrt(c0+2*k*c1+k*k*c2+(j/1440.)**2)
        yield dict(which=r['which'],sign=r['sign'],phase=phase,cycle=n,center_bjd_tdb=t+k*p,sigma_day=sig,sigma_min=sig*1440.,fwhm_hr=h,depth_ppm=r['depth_ppm'])
def verify(lock):
    if sha(F)!=lock:raise ValueError('require independent timestamp digest')
    seal=json.loads(F.read_bytes())
    for f,d in seal['files'].items():
        if sha(f)!=d:raise ValueError(('modified input',f))
    return seal
def main():
    if F.exists():raise FileExistsError(F)
    assert sha(MT/'forecast_lock.json')=='923787d30cc44a6a38ea3dcf7d69ac2d9c976067a85fc3412650fc57b83b7d77'
    for n in ['mt/stars.csv','mt/forecast.csv','mt/public.json.gz']:
        assert sha(n)==json.loads((MT/'forecast_lock.json').read_bytes())['files'].get(n,json.loads((MT/'assignment.json').read_bytes())['files'].get(n))
    forecasts=[v for v in csv_read(MT/'forecast.csv')if v['tic']==T]
    assert [v['which']for v in forecasts]==['MS00890','MS00891','MS00892','MS00893','MS00894']
    assert [int(v['sign'])for v in forecasts]==[1,-1,-1,-1,-1]
    rows=[t for r in forecasts for phase in [0.,.5]for t in clock(r,phase)]
    write_csv(Q/'prediction.csv.gz',rows)
    paths=['tg_meta.py','tg_prior.py','tg_alias.py','tg_lco.py','tg_bounds.py','tg_plan.py','tg_time.py','mt/assignment.json','mt/forecast_lock.json','mt/forecast.csv','mt/public.json.gz','mt/stars.csv','mt/test/outcomes.csv','mt/posthoc/gaps.csv','mt/posthoc/one_sided.csv','mt/verified.json','mearth/catalog_refs.json','mearth/metadata/257870150/exofop.json','mearth/metadata/257870150/exofop.json.origin']
    paths+=[str(Q/f)for f in ['space.json','lco_bounds.json','claims.json','sky_mention.json','events.csv','cycles.csv','submultiples.csv','harmonics.csv','all_dimming.csv','prediction.csv.gz','BACKGROUND.md']]
    s=dict(utc=datetime.now(timezone.utc).isoformat(),files={v:sha(v)for v in sorted(paths)},target=T,ra=43.26964247679057,dec=16.86437381897744,frame='ICRS, reference epoch 2016.0, pmRA*cos(dec)=3429.0828 mas/year, pmDec=-3805.541 mas/year',
       new_test='Window function only. Retrieve public reduced LCO EXPOSE metadata covering the target from archive-api.lco.global at the registered coordinate. No images, thumbnails, source catalogs, light curves, RVs or photometric measurements. Every prospective retrieval of measurements needs its own separately verified release, using this ephemeris unchanged.',
       priors='Exploratory TESS sectors 43 and 71. The outcome in sector 70 was insufficient. A post hoc one-sided contrast there disagreed between PDC and SAP. MEarth DR11 was previously open and cannot count as independent here. The general existence of LCO coverage and the previously published negative searches are known. API pagination existence established between 2,000 and 7,999 public reduced frames before this lock. We did not inspect any LCO frame fields or observation times before freezing.',
       clock='MS00890, full BJD TDB days, covariance and 3.5 min jitter as in the TESS seal. Linear timing and conditional uncertainties only, no fresh fit, no TTV adjustment, no alternative period allowed. Anchor, period, full width and depth are given by mt/forecast.csv. Half-period phase, opposite sign of primary and four fixed brightening clocks are diagnostics only. Forecast spans BJD 2451544 through 2462503 independent of data availability.',
       proposal_rows=len(rows),metadata='Only LCO public reduced frames matching covers=POINT(43.26964247679057 16.86437381897744), configuration_type=EXPOSE, reduction_level=91. Deduplicate on frame ID. Exposure mid-UTC + built-in TDB and geocentric light-time correction to propagated target direction using Astropy. Geocenter rather than site adds at most 0.022 s of timing displacement. Do not infer power from the API count estimate.',
       viability='Do not authorize photometric measurement if no primary MS00890 window satisfies the minimal coverage screen. At a fixed grid of -2.0 to +2.0 prior sigma in 0.25 sigma steps, require at least six in-window exposures spanning at least 0.45 hours, at least five earlier and five later baseline exposures each between 0.65 and 2.5 widths from the trial center, within a single camera/filter and site. Pool no cameras to meet that threshold. A passing shift says only coverage is possible. Actual analyses must integrate over timing prior, include both signs and masks, injected transits, blind controls and a family penalty encompassing all preceding 369 clocks. Two or more independent events are needed for a recovery. A solitary event has diagnostic value only. No tuning to the selected shift.',
       reserve='Keep all other Teegarden and GJ 4333 observations closed. Public literature and identifiers in BACKGROUND.md count as prior information. No confirmation from this stage.')
    F.write_text(json.dumps(s,indent=2,sort_keys=True)+'\n');verify(sha(F));print(len(paths)+1,len(rows),sha(F))
if __name__=='__main__':main()
