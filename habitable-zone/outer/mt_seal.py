"""One-time lock after discovery and before the first reserved-sector measurement."""
from mt_trial import *
from mt_search import ALLOC
def seal():
    if SEAL.exists()or TEST.exists()or PHOT.exists():raise FileExistsError('cannot lock after access')
    verify(ALLOC);cal,_,_=known();dump('discovery_calibration.csv',cal)
    a=readcsv(MT/'forecast.csv');m=readcsv(MT/'planned.csv')
    assert Counter(x['sign']for x in a)=={'1':30,'-1':113}and len(m)==100
    for r in m:sources(r)
    review={}
    for n in ['peaks.csv.gz','alias.csv.gz','shape_events.csv.gz']:
        raw=gzip.decompress((MT/n).read_bytes())
        review[n]=dict(csv_sha256=sha(raw),rows=raw.count(b'\n')-1)
    put(MT/'discovery_tables.json',(json.dumps(review,indent=1,sort_keys=True)+'\n').encode())
    src='mt_search.py mt_alias.py mt_shape.py mt_ephem.py mt_hold.py mt_trial.py mt_seal.py transit_kernel.cpp mx_filter.py mx_tess.py mx_plan.py me_filter.py me_experiment.py me_refine.py me_inventory.py me_quality.py me_stress.py me_search.py me_score.py'.split()
    src+=[str(MT/f)for f in 'assignment.json sources.csv.gz stats.csv.gz summary.csv alias_stats.csv shapes.csv.gz discovery_tables.json discovery_calibration.csv selection.csv.gz forecast.csv epochs.csv.gz planned.csv'.split()]
    src+=[str(M/f)for f in ['test/outcomes.csv','extra_test/outcomes.csv','extra_test/combined.f8.gz','forecast_lock.json','extra/registration.json']]
    doc=dict(utc=stamp(),allocation=ALLOC,files={f:sha(Path(f).read_bytes())for f in sorted(src)},roles=dict(Counter(x['method']for x in m)),
        discovery='TESS-only exploratory search on the newly assigned split after an earlier unsuccessful MEarth-selected trial. Every input used for timings, depth and sign selection was discovery. The 39 selected fields are distinct. Clocks on previously used TESS exposures are eligible only on unused sectors. The shared pair 76349243/76349247 cannot be used for mutually independent evidence. Public ancillary catalogs and prior TCE parameters were available. No reserve measurement has been opened in this experiment.',
        eligibility='Same shape, score and catalog filters at both signs. Exclude fitted period ratios within 0.002 of m/n at m,n<=6 in the supplied discovery prior catalog. Retain at most four ranked aliases per star and sign after this cut. In all, 30 dimmings (24 rocky proxies) and 113 brightenings, 143 additional clocks. Explicitly retain the untestable records. The LHS 1140 b exploratory search initially preferred a 39.85 d alias. Enumerating integer cycles recovered the published 24.737 d clock. Calibration uses four known signals on the eight already opened sectors.',
        timing='Primary centers and errors are full BJD TDB days and one-sigma conditional widths. Use the parameters and covariance in mt/forecast.csv, full list in mt/epochs.csv.gz and the ephemerides in me_filter.py. No refitting on the reserve. Omit epochs wider than 0.70 FWHM. Planned visits must contain a nominal usable forecast in the file stamp interval from -1 to +30 days. Actual FITS coverage can differ. All preselected clocks on each authorized field use the same actual visits.',
        planned='Open only the 100 unique reserve exposures in mt/planned.csv. Do not open replacement observations or other reductions. Require integrity and identity checks where provided, preserve all receipts and failures. The two TARS measurements have no alternate aperture statistic and cannot by themselves pass a raw aperture check. Cutouts use the target coordinates propagated to the observing epoch, 7-by-7 pixels, a fixed background and radii of 1.7 and 2.5 pixels. Recompute light time to the target using Earth barycentric coordinates neglecting the much smaller spacecraft displacement. These measurements do not establish pixel-level source localization.',
        comparison='Apply the identical signed windows as in the earlier two tests, masking every prior TCE and any known TOI +/-0.8 duration around primary and secondary. Same 65535 synchronized within-sector rotations and rank convention. The family size is 369 including all 226 older tests. Record new and combined maximum statistics and recompute earlier corrected probabilities separately without changing their original disposition. This conditional correction does not account for all scientific search choices. Discovery and test direction were selected after earlier negative results.',
        decision='As in me_experiment.report, both family-maximum and Bonferroni p<=0.01, at least two usable events with individual signed z>=3, signed stacked z>=7, largest weight<=0.80, minimum leave-one-out z>=2.8, SAP or alternate aperture signed z>=4, depth ratio between 0.40 and 1.75, reduced chi-square<=4, |secondary| and |odd/even| z<4 when available, no event at z<=-4. Fewer than two events is insufficient. Controls require at least one, PDC z>=7, SAP z>=4. Repeat alone is not validation.',
        prior_knowledge='For Teegarden TIC 257870150 the 2024 paper https://arxiv.org/abs/2402.00923 describes all three TESS sectors and short-period sensitivity of order half an Earth radius. Its general S70 trend is public prior knowledge. The actual observations, ephemeris depths and event timings of S70 remain held out. Seek a further fully independent dataset in the event of a repeat. All signatures require file-level and literature novelty checks before any claim.')
    put(SEAL,(json.dumps(doc,sort_keys=True,indent=2)+'\n').encode())
    d=sha(SEAL.read_bytes());validate(d)
    print(SEAL,d,len(src),sum(Path(f).stat().st_size for f in src))
if __name__=='__main__':seal()
