"""Offline reconstruction of roles, selected clocks and two discovery scans."""
from hx_confirm import confirm as verify_preflight,DS
from hx_search import *
from hx_post import supplement
from uv_replay import same
import tempfile,shutil,sys,subprocess,argparse
ROOT=Path(__file__).resolve().parent
def stage(complete=False):
    auth=authorize(DS);permit(TIME_SHA)
    if len(auth['scope']['requests'])!=4:raise ValueError('request count')
    if complete:
        verify_preflight();D=check_outputs(DS,'discovery')
        if Counter(r['id']for r in D['new25'])!={ID1:23,ID2:99}:raise ValueError('HIRES')
        if Counter(r['id']for r in D['rvbank'])!={ID1:62,ID2:6}:raise ValueError('RVBank')
        if len(set(r['spectrum_id']for r in D['daceB']))!=22:raise ValueError('ESPRESSO')
    print('PASS verified roles and registration',len(roles()),'D rows, 77 closed T rows',flush=True)
def repeat(complete=False):
    stage(complete)
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.hx-scratch-')as tmp:
        root=Path(tmp);audit=HXR/'audit';overlap(root);geometry(root)
        n=0
        for f in sorted(root.glob('*.csv')):
            same(audit/f.name,f);n+=1
        if dig(root/'stellar.json')!=dig(audit/'stellar.json'):raise ValueError('stellar assumptions')
        v,d=roster();write(root/'roster.csv',v);write(root/'distance.csv',d)
        for k in ('roster.csv','distance.csv'):same(HXR/k,root/k)
        if n!=6:raise ValueError('time replay')
        print('PASS 8 tables and geometry JSON from timing and historical roles',flush=True)
        synth=self_test();reference=raw(LOCK)['synthetic']
        for k in synth:
            for col,y in synth[k].items():
                if not np.isclose(y,reference[k][col],rtol=1.e-6,atol=1.e-6):raise ValueError('synthetic control')
        print('PASS both synthetic period recoveries',flush=True)
        if complete:
            dest=root/'rebuilt';summary(DS,dest)
            wanted=HXR/'result';names={x.name for x in wanted.glob('*.csv')}
            if len(names)<8 or names!={x.name for x in dest.glob('*.csv')}:raise ValueError('analysis tables')
            for f in sorted(names):same(wanted/f,dest/f)
            print('PASS',len(names),'discovery outcome tables',flush=True)
            checks=root/'posthoc';supplement(checks)
            for f in ['annual.csv','instrument.csv','boundary.csv']:same(HXR/'diagnostics'/f,checks/f)
            print('PASS 3 supplementary D-only stress checks',flush=True)
    print('No network access.',flush=True)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--worker',action='store_true');parser.add_argument('--design',action='store_true');parser.add_argument('--local',action='store_true');args=parser.parse_args()
    os.chdir(ROOT)
    if args.worker:repeat(not args.design);return
    if not args.local:
        rec=raw(ROOT/'hx_manifest.json')
        for name,req in rec['files'].items():
            p=Path(name)
            if not p.resolve().is_relative_to(ROOT)or dig(p)!=req:raise ValueError('file '+name)
        print('PASS release integrity',len(rec['files']),flush=True)
    env=dict(os.environ);env.pop('HIST',None)
    for k in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):env[k]='1'
    env.update(PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(ROOT))
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.hx-astropy-') as conf:
        env.update(XDG_CACHE_HOME=conf,XDG_CONFIG_HOME=conf)
        subprocess.run([sys.executable,'-B','hx_replay.py','--worker']+(['--design']if args.design else[]),cwd=ROOT,env=env,check=True)
if __name__=='__main__':main()
