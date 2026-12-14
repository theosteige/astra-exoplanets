"""Early public identifiers, ExoFOP notes, file names and catalogued periods. No independent observation products."""
from me_data import *
import re,prior_art
from collections import defaultdict
P=M/'metadata'
def candidates():
    known={r['tic']for r in getcsv('catalog_hits.csv')}
    data=getcsv('derived/admitted.csv');top={}
    for q in data:
        t=q['tic'];s=float(q['zs'])
        if s>top.get(t,0.):top[t]=s
    a,st,links,prev=roster();rows=[]
    for r in st.values():
        t=r['tic']
        if t in top or t in known:rows.append(dict(tic=t,tm=r['tm'],name=r['name']or'2MASS J'+r['tm'],score=top.get(t,0.)))
    return sorted(rows,key=lambda r:(-r['score'],int(r['tic'])))
def exo():
    prior_art.root=P;P.mkdir(parents=True,exist_ok=True);rows=[]
    for v in candidates():
        tid=v['tic'];root=P/tid;new=not(root/'metadata.json').exists()
        try:
            if new:prior_art.check(int(tid),v['name'])
            d=json.loads((root/'metadata.json').read_bytes())
            models=sorted(set(str(r['per'])for r in d['planet_parameters']if r.get('per')))
            rows.append(dict(tic=tid,name=v['name'],url=d['exofop'],raw_sha256=d['sha256'],status='ok',models=' '.join(models),tags=len(d['tags']),files=len(d['uploaded_files']),reports=len(d['reports'])))
        except Exception as e:
            print('error',tid,type(e).__name__,str(e)[:124],flush=True)
            rows.append(dict(tic=tid,name=v['name'],url='',raw_sha256='',status=type(e).__name__,models='',tags='',files='',reports=''))
        if new:time.sleep(.25)
    write('derived/exofop.csv',rows);print('records',len(rows),Counter(q['status']for q in rows),flush=True)
def tces():
    import pyarrow.parquet as pq,pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    f=Path(os.environ['HIST'])/'data/index/events.parquet'
    a,st,links,prev=roster();ids=[int(r['tic'])for r in st.values()]
    columns='tceid tic plnt_num sectors period period_err time0bt duration depth num_transits model_snr'.split()
    a=pq.read_table(f,columns=columns,filters=[('tic','in',ids)],use_threads=False).to_pylist()
    write('derived/tces.csv',a,cols=columns);print('public TCE hits',len(a),len(set(v['tic']for v in a)),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--tces':tces()
    else:exo()
