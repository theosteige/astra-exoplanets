"""Pin the EPIC 245940514 interval, competing aliases, code and discovery products."""
from pathlib import Path
import csv,json,sys
import numpy as np
from acquire import stamp,sha
from coherent_data import offline
from precision_freeze import dependencies
from c12_archive import EPIC,BASE,LOCK,RELEASE,CACHE,SCOPE,RAW,LEFTOVER,SOURCE,LEFT,RIGHT,A,B,serialize,registered,pin
from c12_predictive import forecasts,TREF,ORDER,VARIANTS,PRIORS
from discovery_windings import CASES

PARENTS={
    'unused19':('647cf98062364e927f0bf525d469f0f2f526086f77b5020cf967b5c368957fdf',
                '370670a1e466a2c4aee6d3e1c5f3408d10778880f53b0de94576068ed24139cd'),
    'faint19':('277d719e758b13afdd8c1d7de2b09dd2255810c411fcd187dc00dc2b782a70e4',
               '22c0c47204a501f9e87a783105c3ea073730952e8cdb561408e53c2df29f6605')}
CODES='c12_archive c12_freeze c12_mock c12_predictive c12_selftest c12_complete_controls discovery_windings windings_power winding_stellar'.split()
PRODUCTS='centers.csv inputs.json models.csv offphase.csv.gz planning.csv posterior.csv.gz rotation.csv'.split()
TESTS='PROTOCOL.md published.csv synthetic.csv synthetic_modes.csv synthetic_weights.csv.gz synthetic_offsets.csv.gz full_panel.csv remaining_shifts.csv.gz self_test.json'.split()


def inputs():
    files=dependencies([Path(s+'.py') for s in CODES])
    for tag,(discovery,result)in PARENTS.items():
        plan=Path('design')/tag/'plan.json'
        report=Path('findings')/tag/'release.json'
        assert sha(plan.read_bytes())==discovery and sha(report.read_bytes())==result
        files.update([plan,plan.parent/'seal.json',report])
        for rec in (json.loads(plan.read_bytes())['inputs'],json.loads(report.read_bytes())):
            for name,h in rec.items():
                p=Path(name)
                assert sha(p.read_bytes())==h,p
                files.add(p)
    for star in CASES:files.update(BASE.parent/str(star)/s for s in PRODUCTS)
    files.update(BASE.parent/s for s in ('METHOD.md','REPORT.md'))
    files.update(BASE/s for s in ('colors.csv','size_sensitivity.csv'))
    files.update(LOCK/s for s in TESTS)
    table=Path('design/unused19/receipts.csv')
    with table.open()as f:src,=[row for row in csv.DictReader(f)if row['epic']==str(EPIC)]
    assert src['url']==SOURCE and src['raw']==RAW and src['sha256']==LEFTOVER
    assert [float(src[k])for k in ('left','right')]==[LEFT,RIGHT]
    assert src['retained']=='2482'and src['excluded']=='867'
    files.add(table)
    assert not any(p.is_absolute()or '..'in p.parts or 'archive'in p.parts for p in files)
    return {str(p):sha(p.read_bytes())for p in sorted(files)}


def freeze():
    sys.addaudithook(offline)
    target=LOCK/'registration.json'
    if target.is_file():when=json.loads(target.read_bytes())['utc']
    else:
        assert not CACHE.exists()and not RELEASE.exists()
        when=stamp()
    data=inputs()
    fc=forecasts()
    q=dict(utc=when,epic=EPIC,campaign=12,scope=SCOPE,source=SOURCE,raw=RAW,discovery=LEFTOVER,
           unseen=[LEFT,RIGHT],guarded_bkjd=[A,B],exposure='both edges inside guarded interval',
           fixed_bkjd=TREF,common_mass=float(fc.mass),samples_per_count=fc.m,
           weights={k:v.tolist()for k,v in fc.weights.items()},
           events=[dict(n=n,cycle=g.j,median_bkjd=g.pivot,
                  q16_q84_bkjd=np.quantile(g.t,(.16,.84)).tolist(),median_ppm=float(np.median(g.h)))
                  for n in ORDER for g in fc.groups[n]],
           no_signal_count=[1],variants=list(VARIANTS),primary_priors=list(PRIORS[:2]),
           decision='Single conjunctive rule in c12_predictive.adjudicate and test_design/PROTOCOL.md. No individual alias may pass separately.',
           calibration='The signed discovery arms, including known planet centers and synthetic challenges, are spent.',
           validity='Internal time split only. Upstream full-series decorrelation could couple segments.',
           restricted='Remote digest verification and explicit interval release required. All other observations remain closed.',
           inputs=data)
    assert len(q['events'])==11
    pin(target,serialize(q))
    digest=sha(target.read_bytes())
    pin(LOCK/'seal.json',serialize(dict(file=str(target),sha256=digest)))
    registered(digest)


if __name__=='__main__':freeze()
