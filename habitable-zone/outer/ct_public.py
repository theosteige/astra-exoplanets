"""Claim and alias metadata only. Do not open any measurements from these services."""
from ct_meta import *
import tt_reports,tt_public,gi_eb,time,sys
def references():
    if (T/'allocation.json').is_file():raise FileExistsError
    tt_reports.V=T
    if not (T/'reports.json').exists():tt_reports.run()
def lookup():
    if (T/'allocation.json').is_file():raise FileExistsError
    f=T/'metadata.json';d=json.loads(f.read_bytes())if f.exists()else {}
    for r in read(T/'stars.csv'):
        t=r['tic']
        if t in d:continue
        try:
            q=d[t]=tt_public.project(t)
            print(t,q['source'],[k for k,v in q['flags'].items()if v],flush=True)
            f.write_text(json.dumps(d,sort_keys=True,indent=2)+'\n')
        except Exception as e:print('error',t,str(e)[:50],flush=True)
        time.sleep(.28)
def eb():
    if (T/'allocation.json').is_file():raise FileExistsError
    gi_eb.G=T
    original=gi_eb.archive
    def projected(q):
        if 'gaiadr4.'in q:q=q.replace(',duplicated_source','')
        return original(q)
    gi_eb.archive=projected;gi_eb.run()
if __name__=='__main__':
    {'refs':references,'fop':lookup,'eb':eb}[sys.argv[1]]()
