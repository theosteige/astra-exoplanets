"""Catalog-level identity, prior-art and archival metadata for seven stars. No exposure access."""
from sj_guard import *
import sp_claims,prior_art
from uf_prior import report
def run():
    if (SJ/'time_lock.json').exists():raise ValueError('sealed')
    a=read(SJ/'stars.csv');root=SJ/'public';root.mkdir(exist_ok=True)
    sp_claims.PUBLIC=root;sp_claims.roster=lambda:a
    sp_claims.orbital();sp_claims.astrometry()
    prior_art.root=root;prior_art.linked=lambda *args:[]
    pool=[];extra={}
    for t in a:
        for tic in t['tic'].split():
            f=root/tic/'metadata.json'
            if not f.exists():
                try:prior_art.check(int(tic),t['target_name'])
                except Exception as exc:
                    print('metadata',tic,type(exc).__name__,flush=True)
                    if '429'in str(exc):raise
                time.sleep(1.2)
            pool.append(dict(t,tic=tic));extra[tic]=[k for k in [t['target_name'],*LABELS[t['target_name']]]if k and len(k)>4 and 'HIP'in k or len(k)>5]
    c=SJ/'claims.json'
    if not c.exists():jwrite(c,report(pool,extra))
if __name__=='__main__':run()
