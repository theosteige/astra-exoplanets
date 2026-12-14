"""Replay the static catalogue sensitivity forecast in an isolated folder. Network-free."""
import os,shutil,tempfile
from pathlib import Path
import gx_power,gx_tess,gx_overlap
from nv_base import dig,read
from tr_clock import preflight
TIME_SHA='2fb9cec24fee34a417ffd5743fa939216c23666027bf33a4da1d4fc5d98fa8be'
def report():
    root=Path.cwd().resolve()
    if len(preflight(TIME_SHA))!=17:raise ValueError('registration')
    keys=['matched.csv.gz','skipped.csv.gz','idealized.csv','prospects.csv.gz','imaging/sightlines.json','tess.csv.gz','tess_power.csv']
    with tempfile.TemporaryDirectory(dir=root,prefix='.static-')as tmp:
        dest=Path(tmp);folder=dest/'gaiaultra'
        for p in (root/'gaiaultra').rglob('*'):
            if not p.is_file()or p.suffix not in ('.csv','.gz','.json'):continue
            q=p.relative_to(root/'gaiaultra')
            if str(q)in keys:continue
            f=folder/q;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,f)
        try:
            os.chdir(dest)
            gx_power.model(gx_power.match());gx_overlap.evaluate();gx_tess.scenarios()
            for key in keys:
                if dig(folder/key)!=dig(root/'gaiaultra'/key):raise ValueError('rebuilt output '+key)
        finally:os.chdir(root)
    print('PASS. Seven static tables reproduced byte for byte. No archive or epoch access.')
if __name__=='__main__':report()
