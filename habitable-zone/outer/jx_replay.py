"""Reproduce the post-selection alias audit with the frozen JR dependency tree."""
import os,sys,hashlib,json
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
def offline(s,arg):
    if s in ('socket.getaddrinfo','socket.connect','socket.bind','socket.sendto','socket.sendmsg'):raise RuntimeError('offline')
sys.addaudithook(offline)
root=Path(__file__).resolve().parent
jr=root.parent/'jr_release'
def verify():
    m=json.loads((root/'jx_manifest.json').read_bytes());sig=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    assert m['earlier']==sig(jr/'jr_manifest.json')=='2a8fe89fd16fc35216d1efe325199ac37255b7630347349d3a6d4c51507ade45'
    for path,b in [(root,m),(jr,json.loads((jr/'jr_manifest.json').read_bytes()))]:
        for k,v in b['files'].items():
            f=path/k
            if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(path.resolve())or sig(f)!=v:raise ValueError(k)
    return m
def run(arg):
    m=verify();print('PASS',len(m['files']),m['earlier'][:12])
    if arg=='--verify':return
    if arg!='--local':raise ValueError('scope')
    os.chdir(jr);sys.path.insert(0,str(jr))
    import jx_diag,jx_window,jx_rotate
    from jr_replay import compare
    done=[]
    def check(name,rows):
        rows=[{k:(format(val,'.10g')if isinstance(val,(float,jx_diag.np.floating))else str(val))for k,val in q.items()}for q in rows]
        compare(root/'jrdiag'/(name+'.csv'),rows);done.append(name)
    for src in (jx_diag,jx_window,jx_rotate):
        src.write_new=check
    jx_diag.D=root/'jrdiag'
    jx_diag.main();jx_window.run();jx_rotate.run()
    assert set(done)=={Path(f).stem for f in m['files']if f.endswith('.csv')}
    print('REPLAY',len(done))
if __name__=='__main__':run(sys.argv[1])
