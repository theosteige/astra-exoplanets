"""One-time registration of MEarth conditional hypotheses before SPOC data.
The replay uses the frozen files. Do not regenerate the timestamped lock.
"""
from me_refine import *
from me_tess import FZ,TS,TR,verify
from me_selftest import selftest
INC='''me_data.py me_score.py me_search.py me_engine.cpp me_stress.py me_quality.py me_inventory.py me_refine.py me_tess.py me_filter.py me_experiment.py me_selftest.py me_prior.py prior_art.py me_protocol.py mearth/allocation.json mearth/products.csv.gz mearth/known_mask.csv'''.split()
DERIVED='''controls.csv diagnostics.csv.gz summary.csv exofop.csv tces.csv quality.csv.gz visits.csv.gz tess_neighbors.csv tess_files.csv tess_index.csv hypotheses.csv.gz forecast.csv epochs.csv.gz public.csv.gz exploratory.json'''.split()
def summarize():
    public=[];allx=getcsv('derived/exofop.csv')
    assert len(allx)==122 and all(x['status']=='ok'for x in allx)
    by={x['tic']:x for x in allx}
    ids=set(r['tic']for r in getcsv('derived/hypotheses.csv.gz'))
    assert len(ids)==42
    for tid in sorted(ids):
        root=M/'metadata'/tid
        cat=json.loads((root/'metadata.json').read_bytes());raw=(root/'exofop.json').read_bytes();j=json.loads(raw)
        assert sha(raw)==cat['sha256']==by[tid]['raw_sha256']
        def val(f):return json.dumps(f,sort_keys=True,separators=(',',':'))
        item=dict(tic=tid,sha256=cat['sha256'],names=j['basic_info'].get('star_names',''),tags=val(cat['tags']),uploaded_files=val(cat['uploaded_files']),reports=val(cat['reports']),parameters=val(cat['planet_parameters']),tois=val(j.get('tois',[])),ctois=val(j.get('ctois',[])),time_series=len(j.get('time_series',[])),companions=len(j.get('stellar_companions',[])))
        public.append(item)
    write('derived/public.csv.gz',public)
    prior={}
    for key in ('admitted.csv','trials.csv.gz','stress.csv.gz'):
        f=Q/key;b=f.read_bytes();tab=gzip.decompress(b)if f.suffix=='.gz'else b
        prior[key]=dict(sha256=sha(b),nbyte=len(b),csv_sha256=sha(tab),n=tab.count(b'\n')-1)
    put(Q/'exploratory.json',(json.dumps(prior,sort_keys=True,indent=2)+'\n').encode())
def lock():
    if FZ.exists()or TS.exists()or TR.exists():raise FileExistsError('cannot replace a forecast or register after TESS access')
    check(CODE)
    selftest();summarize()
    files=sorted(set(INC+['mearth/derived/'+f for f in DERIVED]+list(check(CODE)['files'])))
    terms=dict(utc=stamp(),allocation=CODE,files={n:sha(Path(n).read_bytes())for n in files},
        hypothesis='MEarth DR11, 166 conditional clocks in 42 distinct TICs after no-previous-TCE selection. The 72 dimmings and 94 brightenings share thresholds. Nominal radius estimates and HZ boundaries are diagnostic only.',
        scope='Only the 192 exact prospective and 16 exact calibration TESS 120 s light curves in derived/tess_files.csv. Exclude any other TESS product and all imaging, follow-up and radial velocities. Treat TIC 157086919 and its neighbor 157086922 as sharing a TESS footprint.',
        controls='Retrospective LHS 1140 b,c and LHS 3844 b plus known substellar TOI-1779.01. Calibration only. LHS 3844 b depth 3891 ppm from https://exo.mast.stsci.edu/exomast_planet.html?planet=LHS3844b supersedes the diagnostic host summary column. LP 261-75 depth uses a published TCE. TESS control outcomes cannot validate a candidate.',
        publication='No public novelty asserted. Preliminary catalog, ExoFOP target metadata including community tags and uploaded file inventories, prior TCE and identification checks. Full file content, aliases, literature and external lists must be checked before any claim. No private work inference.',
        schedule='Use the BJD TDB center, period, variance and covariance in derived/forecast.csv for every epoch. Explicit days and conditional 1-sigma timing widths in derived/epochs.csv.gz. No fitted TESS timing. Omit centers with forecast sigma exceeding 70 percent of FWHM. The supplied discovery depth and radius are unvalidated MEarth estimates. No de-aliasing after access.',
        input='FITS identity and timing checks. Only QUALITY zero and finite positive PDC and SAP. Compute each event on a 2 min raster using interpolated flanks. Full equations and windows in me_filter.py. Secondary offsets +0.5 period. Raw flux and processed flux are sensitivity tests on the same readings.',
        null='Use 65535 synchronized circular phase rotations per target-sector to preserve serial patterns in that sector. Joint random shifts within a star/sector across periods. Offsets are independent between sectors. This assumes exchangeability of ephemeris phases across visits, not guaranteed by spacecraft sampling. Calibration stars never enter the 166-test family. The event statistic is positive signed inverse-variance depth z if at least two usable epochs have individual z>=2 and maximum weight<=0.80, otherwise zero. Include the unshifted statistic once, count ties against a claim. Bonferroni p and per-rotation family maximum p must both be <=0.01. Correction covers this archive test alone, not other surveys.',
        gate='In addition require total PDC signed z>=7, at least two events each >=3, largest information share <=0.80, all leave-one-event-out z>=2.8, SAP signed z>=4, ratio to MEarth depth 0.40 to 1.75, reduced depth chi-square <=4, absolute secondary and odd/even z<4 if available, no reverse event at z<=-4. Fewer than two usable events is insufficient. Identical rules for signed brightening controls. Calibration recovered for >=1 event, PDC z>=7 and SAP z>=4. Test flags are follow-up leads only. No statistical validation or dynamical confirmation tested here.')
    put(FZ,(json.dumps(terms,sort_keys=True,indent=2)+'\n').encode())
    d=sha(FZ.read_bytes());verify(d)
    print(FZ,d,len(files),sum(Path(f).stat().st_size for f in files))
if __name__=='__main__':lock()
