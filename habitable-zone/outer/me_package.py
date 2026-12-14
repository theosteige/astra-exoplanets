"""Collect the compact hashed MEarth release after a complete isolated replay."""
from mx_replay import *
import platform,subprocess,importlib.metadata as metadata
from datetime import datetime,timezone
def main():
    if Path.cwd()!=HERE:raise ValueError('run inside the evidence directory')
    log=M/'mx_replay.log';b=log.read_text()
    if not b.rstrip().endswith('verified all combined '+XHASH+' committed files 75'):raise RuntimeError('replay absent')
    names=sorted(set(code_and_files()['files'])|set(check_extension()['files'])|{str(REG),'mx_replay.py','ME.md','me_package.py',str(log)}|{str(p)for p in (M/'extra_test').glob('*')if p.is_file()})
    files={k:digest(HERE/k)for k in names}
    report=dict(utc=datetime.now(timezone.utc).isoformat(),files=files,first=EXPECTED,extension=XHASH,
                python=platform.python_version(),system=platform.system(),architecture=platform.machine(),compiler=subprocess.check_output([os.getenv('CXX','c++'),'--version'],text=True).splitlines()[0],
                versions={q:metadata.version(q)for q in ['numpy','scipy','astropy','requests']},
                replay='python -B mx_replay.py --local .',observations={'ground':327,'tess_primary':208,'tess_more':126},stages='Complete isolated stage from hash-checked observation caches. Frozen source lists, mask inputs and stellar metadata. The primary and supplementary event files, all outcomes and the two families of 65535 rotations were compared. Download commands are implemented separately in the same replay and were not rerun across the network during this local check.')
    output=M/'verified.json';output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    root=HERE/'me_release';root.mkdir(exist_ok=True)
    for f in list(files)+[str(output)]:
        target=root/f;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(f,target)
        if digest(target)!=digest(HERE/f):raise RuntimeError(f)
    subprocess.run([sys.executable,'-B','mx_replay.py','--part','audit'],cwd=root,check=True)
    print('verified release',len(files)+1,digest(output),sum((HERE/q).stat().st_size for q in files))
if __name__=='__main__':main()
