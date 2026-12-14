"""Administrative correction to an output count assertion. Preserve the measured scores."""
from pathlib import Path
from datetime import datetime,timezone
import sys,hashlib,json
from ast import parse,dump
P=Path('findings/neighbor_aliases')
LOCK='0910c582c15573daaf3bee971752075c8b19cc52cbd21dfe4ae045c996fc774c'
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def extract():
    s=Path('neighbor_aliases.py')
    assert __debug__ and digest(P/'protocol.json')==LOCK
    assert digest(s)==json.loads((P/'protocol.json').read_bytes())['inputs'][str(s)]
    a=s.read_text()
    old="len(DATA['alternating'])==3*(3*4*2+95)"
    new="len(DATA['alternating'])==3*(3*5*2+95)"
    assert a.count(old)==1 and new not in a
    b=a.replace(old,new)
    # The only changed expression is the right side of the final output count comparison.
    x=parse(a);y=parse(b)
    from ast import walk,Assert
    xx=[v for v in walk(x)if isinstance(v,Assert)]
    yy=[v for v in walk(y)if isinstance(v,Assert)]
    m=[(u,v)for u,v in zip(xx,yy,strict=True)if dump(u)!=dump(v)]
    assert len(m)==1
    u,v=m[0];v.test=u.test;assert dump(x)==dump(y)
    return s,b
def main():
    src,text=extract();p=P/'row_count.json'
    if sys.argv[1:]==['--freeze']:
        assert not p.exists() and not list(P.glob('*.csv.gz'))
        files=[Path('neighbor_audit.py'),src,P/'protocol.json',P/'failed_output_count.txt']
        doc=dict(utc=datetime.now(timezone.utc).isoformat(),description='Final table size only. Five streams: full, fc, ss, plain, difference. The first run stopped before writing or printing scores.',
            old=357,correct=375,code=hashlib.sha256(text.encode()).hexdigest(),inputs={str(q):digest(q)for q in files})
        p.write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')
        print(digest(p));return
    assert len(sys.argv)==3 and sys.argv[1]in ('--check','--spent-only') and sys.argv[2]==digest(p)
    doc=json.loads(p.read_bytes())
    for q,h in doc['inputs'].items():assert digest(Path(q))==h
    assert hashlib.sha256(text.encode()).hexdigest()==doc['code']
    sys.argv[2]=LOCK
    exec(compile(text,str(src),mode='exec'),{'__name__':'__main__','__file__':str(src.resolve())})
if __name__=='__main__':main()
