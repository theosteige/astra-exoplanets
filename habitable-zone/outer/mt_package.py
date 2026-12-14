"""Collect the TESS-first audit after a complete fresh-stage replay."""
from mt_replay import *
import platform,subprocess,importlib.metadata as metadata
from datetime import datetime,timezone
def main():
    if Path.cwd()!=HERE:raise ValueError('work from the evidence directory')
    log=MT/'replay.log'
    if not log.read_text().rstrip().endswith('verified TESS-first all '+B+' 72 registered files'):raise ValueError('missing replay')
    paths=sorted(set(files())|{str(log),'MT.md','mt_replay.py','me_replay.py','mt_edge.py','mt_package.py'}|{str(q)for p in [MT/'test',MT/'posthoc']for q in p.glob('*')if q.is_file()})
    checks={p:digest(HERE/p)for p in paths}
    summary=dict(utc=datetime.now(timezone.utc).isoformat(),files=checks,allocation=A,forecast=B,
         python=platform.python_version(),system=platform.system(),architecture=platform.machine(),
         compiler=subprocess.check_output([os.getenv('CXX','c++'),'--version'],text=True).splitlines()[0],
         versions={k:metadata.version(k)for k in ['numpy','scipy','astropy','requests']},
         command='python -B mt_replay.py --local .',exposures=dict(discovery=331,control=8,reserved_test=100),
         replay='Offline full recomputation from verified light-curve cache and fixed roster. Network retrieval is a separate supported mode. The replay also compares the post hoc one-sided diagnostic.')
    v=MT/'verified.json';v.write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
    root=HERE/'mt_release';root.mkdir(exist_ok=True)
    for f in list(checks)+[str(v)]:
        target=root/f;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(f,target)
        if digest(target)!=digest(HERE/f):raise RuntimeError(f)
    for opts in [['--part','audit'],['--local','..']]:
        subprocess.run([sys.executable,'-B','mt_replay.py']+opts,cwd=root,check=True)
    print('verified TESS release',len(checks)+1,digest(v),sum((HERE/q).stat().st_size for q in checks))
if __name__=='__main__':main()
