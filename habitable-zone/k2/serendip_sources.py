"""Stage or verify the fixed metadata used for the 27 repeated K2 targets.

The telescope rosters used for exclusion are represented by their hashes,
per-object identity flags and minimum separations. No private project is
needed to verify target selection or repeat the science analysis.
"""
import json,sys,gzip
from pathlib import Path
import pandas as pd
from acquire import sha,D,A
from nearby_catalog import pin
from block19_catalog import read
from serendip_guard import RUN as STAGE
from serendip_astro import RUN
from serendip_power import compute


def freeze(root):
    # Live environment only. Store the public query responses, roster
    # digests, derived masks, original candidate census and uncertainty logs.
    old=sorted([D/'sample.csv',*[p for p in D.glob('*/sample.csv')if p.parent!=RUN],
        D/'fill_track/positive.csv',D/'host_inventory/census.csv.gz'])
    used=set()
    sources={}
    for p in [*old,root/'outer/kbridge/eligible.csv']:
        key='outer/kbridge/eligible.csv'if p.name=='eligible.csv'else str(p)
        a=pd.read_csv(p,dtype=str)
        if 'epic'in a:used.update(pd.to_numeric(a.epic,errors='coerce').dropna().astype(int))
        sources[key]=dict(rows=len(a),sha256=sha(p.read_bytes()))
    m=json.loads((D/'split.json').read_bytes())['sources']
    for k,meta in m.items():assert sha((A/k).read_bytes())==meta['sha256']
    f=dict(excluded=sources,n_excluded=len(used),archives=m,source='Static screening of previously unselected K2 repeaters. No new measurements.')
    pin(RUN/'rosters.json',(json.dumps(f,indent=2)+'\n').encode())
    pin(RUN/'excluded_epics.txt.gz',gzip.compress((''.join(str(v)+'\n'for v in sorted(used))).encode(),mtime=0))
    for p in [*STAGE.glob('tic_*.json'),*STAGE.glob('gaia/g3_*')]:
        pin(RUN/p.relative_to(STAGE),p.read_bytes())
    for n in ['guarded.csv','guard.csv','inputs.json','files.csv','positions.csv','guards64.csv','extra.csv','extra.json',
              'noise.csv','power3.csv','residual.csv.gz','classified.csv.gz']:
        pin(RUN/n,(STAGE/n).read_bytes())
    for s,n in [('residual.py','repeaters.py'),('tic_static.py','tic_static.py'),('opportunities.py','classify.py')]:
        text=(STAGE/s).read_text()
        if s=='residual.py':
            a=text.index('used=set()');b=text.index("q['allocated']")
            text=text[:a]+"import gzip\nused=set(map(int,gzip.decompress(Path('design/serendip/excluded_epics.txt.gz').read_bytes()).splitlines()))\n"+text[b:]
        if s=='tic_static.py':
            text=text.replace("p=D/f'tic_{n:02d}.json'","p=Path('design/serendip')/f'tic_{n:02d}.json'")
            text=text[:text.index("  q=session().get(")]+"  raise OSError('Missing static response')\n"+text[text.index(" tables+=data"):]
        pin(RUN/'census'/n,text.encode())

def verify():
    for p in sorted(RUN.glob('tic_*.meta.json')):
        r=json.loads(p.read_bytes());b=p.with_name(p.name.replace('.meta','')).read_bytes()
        assert sha(b)==r['sha256']and len(json.loads(b)['data'])==r['n']
    residual=read(RUN/'residual.csv.gz');initial=read(RUN/'classified.csv.gz')
    assert len(residual)==8622 and residual.plausible.sum()==len(initial)==1460
    x=read(RUN/'guarded.csv');m=json.loads((RUN/'inputs.json').read_bytes())
    z=read(RUN/'guard.csv')
    assert list(x.epic)==list(z.epic)==list(initial[initial.good].epic)
    keys=[k for k in m['guards']if k!='FFIinitial']
    bad=z[keys].any(axis=1)|z[[k+'_duplicate'for k in keys]].any(axis=1)
    for k in keys:
        bad|=z[k+'_arcsec'].lt(max(m['guards'][k]['limit'],315.)+x['pad'])
    assert (x.raw_clear==(~bad&~x.prior_tic&x.alternate_product.isna())).all()
    assert (x.clear==(x.raw_clear&x.prior.isna()&x.idproof&x.ntic.eq(1)&x.epochcheck.lt(2.))).all()
    # The calculations use DR3 positions and the raw parallax. Missing
    # astrometric flags are unknown and are not assigned a value of zero.
    if '--dr4'in sys.argv:raise ValueError('Power plan frozen on DR3')
    k,q=compute();x=read(RUN/'power3.csv')
    assert len(q)==64 and len(q[q.high])==9 and len(q[q.secondary])==18
    compare='epic tid source_id primary clear resolved G r mass t lum prv prg pmg pem nearest ruwe pair16 pair25 multi16 multi25 single25 clean high secondary'.split()
    pd.testing.assert_frame_equal(x[compare],q[compare],rtol=1.e-9,atol=1.e-10,check_dtype=False)
    pd.testing.assert_frame_equal(k,read(RUN/'noise.csv'),rtol=1.e-9,atol=1.e-10,check_dtype=False)
    z=read(RUN/'extra.csv');assert list(q.epic)==list(z.epic)
    v=z[q.high|q.secondary]
    assert not v.filter(regex='_id$').any(axis=None)
    assert v.drop(columns='all_short_geometry_arcsec').filter(regex='_arcsec$').min().min()>400.
    return q

if __name__=='__main__':
    if '--stage'in sys.argv:freeze(Path(sys.argv[-1]))
    v=verify()
    print('Repeaters',len(v),'primary',int(v.high.sum()),'secondary',int(v.secondary.sum()))
