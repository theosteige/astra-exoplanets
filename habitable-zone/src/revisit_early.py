"""Use the first TESS PRF library for sectors 1 through 3 with isolated cache.

For all later visits call the original response with its existing cache. The
forecast, photometry, statistic and phase reference remain unchanged. All commands
run serially except independent HTTP transfers and the locked scoring process.
"""
from pathlib import Path
import sys,json,contextlib
import revisit_pixels as px, revisit_lock as lk, revisit_score as score
import revisit_photometry as phot, revisit_field as fld
xp=fld.xp
BASE='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0001/'
@contextlib.contextmanager
def model_epoch(s):
    assert s>0
    if s>=4:
        yield
        return
    previous=xp.PRFBASE,xp.RAW
    assert xp.PRFBASE.endswith('/start_s0004/')
    xp.refs.cache_clear()
    try:
        xp.PRFBASE=BASE
        xp.RAW=previous[1]/'s0001'
        yield
    finally:
        xp.PRFBASE,xp.RAW=previous
        xp.refs.cache_clear()
def early_response(r,manifest):
    with model_epoch(r['sector']):return xp.response(r,manifest)
def geometry(keys):
    for k in keys:
        for j in fld.jobs(k):
            s=j['sector'];f=fld.HERE/'prf'/f'{k}_{s}.json'
            with model_epoch(s):
                psf,manifest=xp.response(j)
                for z in manifest:
                    fp=xp.RAW/'models'/z['file']
                    receipt=json.loads(fp.with_suffix('.fits.meta').read_bytes())
                    assert receipt['sha256']==z['sha256'] and receipt['url']==xp.PRFBASE+z['file']
                raw=(json.dumps(dict(job=j,prf=manifest),indent=1)+'\n').encode()
                px.write_exact(f,raw)
                print(k,s,j['camera'],j['ccd'],xp.PRFBASE,len(manifest),flush=True)
def main(argv):
    cm=argv[0];name=argv[1]
    if cm=='models':return geometry(list(map(int,argv[1:])))
    code=Path(__file__).resolve()
    if cm=='freeze':
        original=lk.get_codes
        lk.get_codes=lambda:original()+[code,code.parent/'revisit_modulation.py']
        return lk.lock(name,list(map(int,argv[3:])),argv[2].split(','))
    h=argv[2]
    a,_=px.validate(name,h)
    assert a['files'][str(code.relative_to(px.BASE.resolve()))]==px.dig(code)
    phot.response=early_response
    if cm=='retrieve':return px.retrieve(name,h)
    if cm in ('extract','restore'):return px.extract(name,h,cm=='restore')
    if cm=='score':return score.score(name,h,2)
    raise ValueError(cm)
if __name__=='__main__':main(sys.argv[1:])

