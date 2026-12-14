"""Resolve the empty VizieR field with an independent IRSA catalog query."""
from pathlib import Path
from urllib.parse import urlencode
import csv,io,json,sys,gzip
from acquire import sha,stamp,session,write

OUT=Path('design/host_infrared')
RA,DEC=234.077194,-20.382526
URL='https://irsa.ipac.caltech.edu/TAP/sync'
QUERY=("SELECT TOP 1000 designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ph_qual,ext_flg "
       "FROM allwise_p3as_psd WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.8f,%.8f,%.10f))"
       %(RA,DEC,66./3600.))
def run(online):
    p=OUT/'irsa_249609932.csv';j=p.with_suffix('.json')
    if p.exists():
        r=p.read_bytes();m=json.loads(j.read_bytes())
        assert m['sha256']==sha(r)and m['query']==QUERY
    else:
        if not online:raise FileNotFoundError(p)
        with session().get(URL,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=QUERY),timeout=(8,45))as s:
            s.raise_for_status();r=s.content
        if not r[:15].lower().startswith(b'designation,ra,'):raise ValueError(repr(r[:150]))
        m=dict(epic=249609932,url=URL,query=QUERY,utc=stamp(),sha256=sha(r))
        write(p,r);write(j,(json.dumps(m,indent=2)+'\n').encode())
    data=list(csv.DictReader(io.StringIO(r.decode())))
    assert len(data)<1000
    print(len(data),'returned',str(data[:1])[:190])
if __name__=='__main__':run('--retrieve'in sys.argv)
