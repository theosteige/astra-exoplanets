"""Time-only VizieR inventory. No arbitrary URLs, target substitutions or velocity fields."""
from qr_nasa import *
from nv_meta import check,BASE
def authorized(code):
    f=Q/'time_lock.json'
    if dig(f)!=code:raise ValueError('time lock')
    for k,h in json.loads(f.read_bytes())['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError(k)
    rows=read(Q/'tables.csv')
    if len(rows)!=12 or len({x['host']for x in rows})!=10:raise ValueError('allocation')
    for r in rows:
        if r['fields']not in ('recno,BJD','recno,BJD,Inst','recno,Time')or r['host']in ('TOI-1450 A','GJ 4333'):raise ValueError('field or source')
    return rows
def run(code):
    rows=authorized(code);out=Q/'dates';out.mkdir(exist_ok=True)
    for r in rows:
        p=out/(r['id']+'.csv');m=p.with_suffix('.json')
        if p.is_file()and m.is_file():
            if dig(p)!=json.loads(m.read_bytes())['extracted']:raise ValueError('old table')
            continue
        opts={'-source':r['path'],'-out':r['fields'],'-out.max':str(int(r['expected'])+1)}
        for j in range(3):
            d,b=get(BASE,opts,45)
            if d.get('status')==429:raise RuntimeError('rate limit')
            if d.get('status')==200 and b.startswith(b'#'):break
            time.sleep(5.+j*3.)
        try:
            a=check(r,b);write(p,a)
            d.update(extracted=dig(p),lock=code)
            print(r['id'],r['host'],len(a),Counter(z['instrument']for z in a),flush=True)
        except Exception as error:
            print(r['id'],'failure',type(error).__name__,flush=True)
            d.update(failure=type(error).__name__)
        jwrite(m,d);time.sleep(1.4)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
