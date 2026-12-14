"""Reconstruct the registered LCO timing screen and the retrospective MEarth checks.
The registered input is a projection of LCO frame metadata. Never read image URLs.
"""
from tg_plan import *
import tg_old,tg_time
import tempfile,sys,shutil,os,argparse
ROOT=Path(__file__).resolve().parent
DIGEST='5d1819dcf5bdbc5ad5ae82a9624a568a76b4c1002c418ceaef82574373d44f3b'
def checked():
    s=verify(DIGEST);pages=csv_read(tg_time.R/'sources.csv')
    if len(pages)!=27:raise ValueError('incomplete pages')
    for i,r in enumerate(pages):
        p=tg_time.R/f'p{i:04}.json.gz'
        if sha(p)!=r['projected_sha256']:raise ValueError(('page digest',i))
        raw=json.loads(gzip.decompress(p.read_bytes()))
        if raw['query']!={'covers':f"POINT({s['ra']} {s['dec']})",'limit':100,'offset':100*i,'reduction_level':91,'configuration_type':'EXPOSE'}:raise ValueError('query drift')
        if raw['full_api_sha256']!=r['response_sha256']:raise ValueError('source drift')
        if any(set(x)!=set(tg_time.ATTR)for x in raw['rows']):raise ValueError('wrong frame keys')
    return s
def equal(p):
    def read(q):return gzip.decompress(q.read_bytes())if q.suffix=='.gz'else q.read_bytes()
    if p.name=='frames.csv.gz':
        # The API returned insertion order. Archived JSON sorts all field names.
        # Preserve frame ordering and require equality of every named cell.
        if csv_read(p)!=csv_read(ROOT/p):raise ValueError('changed frame metadata')
    elif read(p)!=read(ROOT/p):raise ValueError(('mismatch',str(p)))
    print('reproduced',p)
def stage(s,local,mode):
    def copy(p,source=ROOT):
        p.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(source/p,p)
    for p in [MT/'stars.csv',MT/'forecast.csv']:copy(p)
    if mode in ['all','timing']:
        r=tg_time.R
        copy(Q/'prediction.csv.gz')
        for i in range(27):copy(r/f'p{i:04}.json.gz')
        rows=tg_time.collect(s)
        assert len(rows)==2673
        tg_time.analyze(rows)
        for f in ['sources.csv','frames.csv.gz','bary.csv.gz','coverage.csv.gz','summary.json']:equal(r/f)
    if mode in ['all','old']:
        for f in ['products.csv.gz','links.csv.gz']:copy(Path('mearth')/f)
        for v,prior in tg_old.sources():
            path=tg_old.me.raw_path(v)
            if local:
                copy(path,local)
                copy(path.with_suffix('.json'),local)
            else:
                r=tg_old.me.product(v)
                if r['sha256']!=prior['sha256']:raise ValueError('ground archive changed')
        tg_old.run()
        for f in ['nearest.json','retrospective.csv']:equal(Q/f)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',type=Path,help='Root containing the previously verified mearth/input tree')
    parser.add_argument('--part',choices=['audit','all','timing','old'],default='all')
    a=parser.parse_args();local=a.local.resolve()if a.local else None
    if not __debug__:raise ValueError('assertions required')
    if ROOT!=Path.cwd():raise ValueError('run from this directory')
    s=checked()
    if a.part!='audit':
        with tempfile.TemporaryDirectory(dir=ROOT,prefix='.tg-replay-')as d:
            try:
                os.chdir(d);tempfile.tempdir=d
                os.environ.update(TMPDIR=d,XDG_CACHE_HOME=d,MPLCONFIGDIR=d)
                stage(s,local,a.part)
            finally:os.chdir(ROOT)
    print('verified Teegarden',a.part,DIGEST)
if __name__=='__main__':main()
