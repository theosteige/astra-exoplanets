"""Public catalogue metadata only. No follow-up epochs or named files."""
from gi_meta import *
import time
def run():
    assert not (G/'allocation.json').exists()
    f=G/'metadata.json'
    out=json.loads(f.read_bytes())if f.exists()else {}
    for q in read(G/'census.csv'):
        t=q['tic']
        if t in out or q['interest']!='1':continue
        try:
            x=out[t]=project(t)
            print(t,x['host'][:70],x['flags'],flush=True)
            f.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        except Exception as exc:print('error',t,type(exc),flush=True)
        time.sleep(.4)
if __name__=='__main__':run()
