"""Static public planet hypotheses, aliases and uploaded-file descriptions only."""
from dt_positions import *
from uf_prior import report
import sp_claims,prior_art
def roster():return read(U/'stars.csv')
def main():
    if (U/'time_lock.json').exists():raise ValueError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    v=roster();d=U/'public';d.mkdir(exist_ok=True)
    sp_claims.PUBLIC=d;sp_claims.roster=roster
    sp_claims.orbital()
    prior_art.root=d;prior_art.linked=lambda *args:[]
    for r in v:
        f=d/r['tic']/'metadata.json'
        if f.exists():continue
        try:prior_art.check(int(r['tic']),r['hostname'])
        except Exception as e:
            print(type(e).__name__,flush=True)
            if '429'in str(e):raise
        time.sleep(1.2)
    q=U/'claims.json'
    if not q.exists():
        found=read(U/'simbad.csv.gz');extra={}
        for s in v:
            o=next(z for z in found if z['id']=='Gaia DR3 '+s['source_id'])
            aliases=s['aliases'].split('|')+o['ids'].split('|')+[s['hostname'],s['target_name'],o['main_id']]
            f=d/s['tic']/'metadata.json'
            if f.exists():aliases.extend(n.strip()for n in (json.loads(f.read_bytes()).get('names')or '').split(',')if len(n.strip())>3)
            extra[s['tic']]=list(dict.fromkeys([z for z in aliases if z]))
        jwrite(q,report(v,extra))
    x=json.loads(q.read_bytes());print('sources',len(x['sources']),{k:len(z)for k,z in x['hits'].items()})
if __name__=='__main__':main()
