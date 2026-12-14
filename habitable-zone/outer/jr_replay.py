"""Run the complete discovery-level audit without touching a network or external files."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
def private(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline only')
sys.addaudithook(private)
from jr_search import *
ROOT=Path(__file__).resolve().parent
DESIGN='e3f00a8291458583d0fade7af790a63bd041c131eb8922aaf431a0327f3a2890'
def compare(p,rows):
    original=read(p)
    if len(rows)!=len(original):raise ValueError('count '+str(p))
    for j,(a,b)in enumerate(zip(original,rows)):
        if list(a)!=list(b):raise ValueError('schema '+str(p))
        for k,u in a.items():
            w=b[k]
            if u==str(w):continue
            if k in ('night','role','track','table','recno','tag','dtemp_tag','rv_tag','bl_tag','star','original','correct','sign','passes','n','qualified','secondary','priority','raw','flags','prior','mode','part','kind','rank','index','frequency_index','grid','other_legacy','other_jv_D','other_sp_D','ep2','mass_id','control','n_exp','products'):raise ValueError((p,j,k))
            if not np.isclose(float(w),float(u),atol=1.e-7,rtol=1.e-8,equal_nan=True):raise ValueError((p,j,k,u,w))
def run(cmd):
    os.chdir(ROOT);m=json.loads(Path('jr_manifest.json').read_bytes())
    if m['time']!=CODE or m['allocation']!=DESIGN:raise ValueError('version')
    for k,v in m['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(ROOT)or p.is_symlink()or not p.is_file()or dig(p)!=v:raise ValueError('file '+k)
    x=load_disc(DESIGN,m['release']);old=pull_old()
    print('PASS',len(m['files']),len(x.t),sum(len(t.t)for t in old.values()),'D nights')
    if cmd=='--verify':return
    if cmd!='--local':raise ValueError('command')
    s,v,c=match();p,f=leverage(s);tabs={'schedule':s,'identifiers':v,'counts':c,'leverage':p,'positive':f}
    for key,rows in tabs.items():compare(J/(key+'.csv'),rows)
    z=compute(synthetic(),rep=79)
    if abs(z['selection'][0]['primary_P']-24.675)>.06:raise ValueError('rehearsal')
    science=compute(x,old);files=[]
    for what,rows in science.items():
        if not rows:continue
        q=RESULT/(what+('.csv.gz'if what in ('leave_one','random')else'.csv'))
        compare(q,rows);files.append(q)
    if set(files)!={Path(k)for k in m['files']if Path(k).parent==RESULT}:raise ValueError('output set')
    print('REPLAY',len(tabs)+len(files),'tables',len(science['random']),'null trials',sum(z['priority']for z in science['selection']),'forecast priorities')
if __name__=='__main__':run(sys.argv[1])
