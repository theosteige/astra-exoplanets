"""Freeze available metadata, cohort guards, discovery-only source IDs, and exclusions."""
from pathlib import Path
from ir_fetch import P,R,sha,now,LOCK
import csv,json,gzip,urllib.parse,re
def read(p):return list(csv.DictReader(p.open()))
def seal():
    if LOCK.exists():raise RuntimeError('sealed')
    t='467929202';h=next(x for x in read(P/'observed.csv')if x['tic']==t)
    if h['name']!='GJ 1214'or h['excluded']or h['old_tess']!='none':raise ValueError(h)
    visits=[x for x in read(P/'visits.csv')if x['tic']==t]
    assert len(visits)==34 and sum(x['origin']=='JWST'for x in visits)==3
    z=json.loads((R/'zenodo.json').read_bytes());chosen={}
    for v in z['files']:
        if v['key']not in ('white_lightcurve.txt','lightcurves.txt','Generate plots.ipynb'):continue
        k=v['key'];name={'white_lightcurve.txt':'white','lightcurves.txt':'spectral','Generate plots.ipynb':'schema'}[k]
        chosen[name]=dict(archive='Zenodo',doi='10.5281/zenodo.7703086',key=k,program='JWST MIRI 1803',visit='01803001001',size=v['size'],checksum=v['checksum'],urls=[v['links']['self'],'https://zenodo.org/records/7703086/files/'+urllib.parse.quote(k)+'?download=1'])
    assert len(chosen)==3
    for name,n in [('spitzer1',1533),('spitzer2',12761)]:
        table='J/A+A/563/A21/'+name
        m=(R/('meta'+name+'.html')).read_text()
        assert str(n)+' rows'in m and 'Barycentric Julian date (UTC)'in m
        suffix='?'+urllib.parse.urlencode({'-source':table,'-out.max':30000,'-out.all':''})
        chosen[name]=dict(archive='VizieR',citation='Gillon et al. 2014, A&A 563 A21',table=table,rows=n,urls=['https://'+site+'/viz-bin/asu-tsv'+suffix for site in ['vizier.cfa.harvard.edu','vizier.cds.unistra.fr','vizier.idia.ac.za']])
    sources=['ir_check.py','ir_spitzer.py','ir_jwst.py','ir_inventory.py','ir_gj_meta.py','ir_public.py','ir_seal.py','ir_fetch.py','infr/matched.json','infr/observed.csv','infr/visits.csv','infr/ambiguous.csv','infr/overlap.csv','infr/epic_neighbors.csv','infr/epic_mast.json','infr/epic_sia.json.gz','infr/epic_irac75.json.gz','infr/gj/caom.json.gz','infr/gj/cross.json','infr/gj/zenodo.json.meta.json','infr/spitzer_obslog.txt.json','infr/extrasolarplanets.txt.json']
    sources+=['infr/gj/meta'+n+'.html.meta.json'for n in ('index','spitzer1','spitzer2','trappist')]
    sources+=['infr/jwst_'+n+'.json.gz'for n in ('Nirspec','Niriss','Nircam','Miri')]
    spec=dict(utc=now(),phase='GJ 1214 archival IR discovery allocation. No measurement retrieved at lock.',host=h,known=dict(name='GJ 1214 b',period=1.580404531,epoch_bjd_tdb=2459639.7812619,duration_hr=.86966,depth_ppm=13430.,epoch_source='NASA ps compact and ExoFOP'),prior='Gillon et al. arXiv:1307.6722 report no second detection and strong sensitivity at P<20.9 d. This is a reanalysis of their public photometry with an added discovery epoch. Novelty remains open.',discovery=chosen,metadata=visits,holdout=['All JWST/NIRSpec program 1185 observations including visits 01185018001 and 01185019001','All HST and independent ground data including Gillon TRAPPIST table, MEarth and public archival RVs, conditional on independent exposure audit. No prior bulk archive can count as held-out by default.','Any other TESS or third-party photometry requires separate timetabled prediction lock.'],rules=['No access to holdout before an independently timestamped BJD TDB forecast or explicit retirement.','Treat all Spitzer IRAC apertures and MIRI reductions and wavelengths of identical visits as discovery only, never independent.','Explore comparable signed dimming and brightening searches over the stellar HZ. Use GJ 1214 b for a positive timing and photometric control.','Convert Spitzer Gillon BJD UTC using TDB minus UTC at epoch. Verify JWST time convention via source and positive control.','A solitary transit yields no uniquely anchored period. Retain all aliases. No new confirmation or prior-art clearance implied.'],files={n:sha(Path(n).read_bytes())for n in sorted(sources)})
    b=(json.dumps(spec,indent=2,sort_keys=True)+'\n').encode()
    LOCK.write_bytes(b);print(LOCK,sha(b),len(sources),sum(Path(n).stat().st_size for n in sources))
if __name__=='__main__':seal()
