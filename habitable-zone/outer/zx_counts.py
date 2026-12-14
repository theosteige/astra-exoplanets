"""Obtain the remaining object survey counts with the same coordinate-only schema."""
from zx_match import *
def run():
    safe()
    p=FOLDER/'first12.json';q=json.loads(p.read_bytes())
    if dig(FOLDER/'first12.csv.gz')!=q['output']or q['n']!=12 or q['roster']!=dig(Z/'pool.csv.gz'):raise ValueError('pilot')
    n=len(read(Z/'pool.csv.gz'))
    for i in range(12,n,300):
        m=min(n-i,300);key='set%04d'%i;f=FOLDER/(key+'.json')
        if f.exists():
            t=json.loads(f.read_bytes())
            if t['start']!=i or t['n']!=m or t['roster']!=q['roster']or not t.get('output')or t['output']!=dig(FOLDER/(key+'.csv.gz')):raise ValueError('prior')
            continue
        if not query(i,m,key):break
        time.sleep(2.5)
if __name__=='__main__':run()
