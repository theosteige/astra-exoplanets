"""Published clocks, static catalogs and raw ExoFOP metadata. No uploaded files."""
from yr_targets import *
from uf_prior import report
import sp_claims,prior_art
SEEK=['GJ 625','Wolf 359','HD 147379','LTT 3780','TOI-1685','TOI-1468','TOI-521']
def selected():
    a=[x for x in read(YR/'stars.csv')if x['hostname']in SEEK]
    for t in a:
        extras={'GJ 625':'G 202-48|G202-48','LTT 3780':'G 162-44','TOI-1468':'UCAC4 547-002110','HD 147379':'HD 147379 A|Gl617 A|GJ617A','Wolf 359':'Wolf359|Gl406|CNLeo|GJ406|LHS36'}.get(t['hostname'])
        if extras:t['aliases']+='|'+extras
        t['aliases']='|'.join(sorted(set(t['aliases'].split('|'))-{''}))
    return a
def run():
    a=selected();write(YR/'priority.csv',a)
    root=YR/'public';root.mkdir(exist_ok=True)
    sp_claims.PUBLIC=root;sp_claims.roster=lambda:a
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=root;prior_art.linked=lambda *args:[]
    for r in a:
        f=root/r['tic']/'metadata.json'
        if f.is_file():continue
        try:prior_art.check(int(r['tic']),r['hostname'])
        except Exception as err:
            print('metadata unavailable',r['tic'],type(err).__name__,flush=True)
            if '429'in str(err):raise
        time.sleep(1.75)
    p=YR/'claims.json'
    if not p.is_file():
        names={t['tic']:sorted({v for v in t['aliases'].split('|')+[t['hostname'],t['hip_name'],t['hd_name']]if len(v)>3})for t in a}
        jwrite(p,report(a,names))
    z=json.loads(p.read_text())
    print('catalogues',len(z['sources']),[(k,len(v))for k,v in z['hits'].items()],flush=True)
if __name__=='__main__':
    if (YR/'time_lock.json').exists():raise RuntimeError('locked')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);run()
