"""Collect a portable LCO metadata and MEarth replay."""
from tg_replay import *
import subprocess,platform,importlib.metadata as md
def main():
    s=checked()
    if not (Q/'replay.log').read_text().rstrip().endswith('verified Teegarden all '+DIGEST):raise ValueError('missing complete replay')
    files=sorted(set(s['files'])|{str(F),'tg_old.py','tg_replay.py','tg_package.py','TG.md','me_data.py','me_fetch.py','me_score.py','mearth/products.csv.gz','mearth/links.csv.gz','tg_more.py','tg_deposits.py'}|{str(Q/f)for f in ['Tee_mast.json','deposits.json','nearest.json','retrospective.csv','replay.log']}|{str(f)for f in tg_time.R.glob('*')if f.is_file()})
    v=Q/'verified.json'
    report=dict(utc=datetime.now(timezone.utc).isoformat(),files={f:sha(f)for f in files},registration=DIGEST,
         python=platform.python_version(),os=platform.system(),architecture=platform.machine(),versions={n:md.version(n)for n in ['numpy','astropy','scipy','requests']},
         command='python -B tg_replay.py --local .',frames=2673,images=0,ground=7460,
         replay='Recomputes the entire LCO coverage test from frozen projections with response hashes. Retrospective consistency uses the seven cached MEarth light curves. The source search and TESS discovery diagnostics are prior inputs.')
    v.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    root=ROOT/'tg_release'
    for f in files+[str(v)]:
        p=root/f;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,p)
        if sha(f)!=sha(p):raise ValueError(str(f))
    for flags in [['--part','audit'],['--local','..']]:
        subprocess.run([sys.executable,'-B','tg_replay.py']+flags,cwd=root,check=True)
    print('verified Teegarden release',len(files)+1,sha(v))
if __name__=='__main__':main()
