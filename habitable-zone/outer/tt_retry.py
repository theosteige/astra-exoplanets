"""Retry missing ExoFOP metadata without changing the frozen retrieval code."""
from tt_public import *
def run():
    f=V/'fop.json.gz'
    rows=json.loads(gzip.decompress(f.read_bytes()));complete={q['tic']for q in rows}
    for r in read(V/'stars.csv'):
        t=r['tic']
        if t in complete:continue
        print('retry',t,flush=True)
        for k in range(2):
            try:d=project(t)
            except Exception as e:
                print(type(e).__name__,str(e)[:83],flush=True)
                if not k:time.sleep(3.)
                continue
            rows.append(d);break
    (V/'fop_final.json.gz').write_bytes(gzip.compress(json.dumps(rows,indent=2,sort_keys=True).encode(),mtime=0))
    print('records',len(rows),flush=True)
if __name__=='__main__':run()
