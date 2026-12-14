"""Published clocks, static catalogs and raw ExoFOP metadata. No uploaded files."""
from nd_static import *
from uf_prior import report
import sp_claims,prior_art

def selected():
    return read(ND/"stars.csv")
def run():
    a=selected()
    if not(ND/'priority.csv').exists():write(ND/'priority.csv',a)
    if a!=read(ND/'priority.csv'):raise ValueError('priority')
    root=ND/'public';root.mkdir(exist_ok=True)
    sp_claims.PUBLIC=root;sp_claims.roster=lambda:a
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=root;prior_art.linked=lambda *args:[]
    for r in a+[dict(tic='353969903',hostname=LA)]:
        f=root/r['tic']/'metadata.json'
        if f.is_file():continue
        try:prior_art.check(int(r['tic']),r['hostname'])
        except Exception as err:
            print('metadata unavailable',r['tic'],type(err).__name__,flush=True)
            if '429'in str(err):raise
        time.sleep(1.75)
    p=ND/'claims.json'
    if not p.is_file():
        names={t['tic']:sorted({v for v in t['aliases'].split('|')+[t['hostname'],t['hip_name'],t['hd_name']]if len(v)>3})for t in a}
        for r in a:
            if not r['tm']:
                label=json.loads((root/r['tic']/'metadata.json').read_bytes())['names']
                r['tm']=re.search(r'2MASS J([0-9]{8}[+\-][0-9]{7})',label).group(1)
        if any(not r['tm']for r in a):raise ValueError('2MASS')
        jwrite(p,report(a,names))
    z=json.loads(p.read_text())
    print('catalogues',len(z['sources']),[(k,len(v))for k,v in z['hits'].items()],flush=True)
if __name__=='__main__':
    if (ND/'time_lock.json').exists():raise RuntimeError('locked')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);run()
