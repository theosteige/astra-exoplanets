"""Retry only archive metadata conversion failures. Do not retrieve attachment contents."""
import tt_public
from tx_rank import *
import requests,time
def run():
    if (X/'lock.json').exists():raise FileExistsError
    f=X/'fop.json.gz';saved=json.load(gzip.open(f));have={r['tic']for r in saved}
    for t in [r['tic']for r in read(X/'stars.csv')if r['tic']not in have]:
        for j in range(3):
            try:
                q=tt_public.project(t);print('recovered',t,flush=True);saved.append(q);break
            except Exception as e:print(t,j,type(e).__name__,str(e)[:64],flush=True)
            time.sleep(2.+2.*j)
    ids={r['tic']for r in saved}
    print('complete',len(ids),flush=True)
    (X/'fop_final.json.gz').write_bytes(gzip.compress(json.dumps(saved,indent=2,sort_keys=True).encode(),mtime=0))
if __name__=='__main__':run()
