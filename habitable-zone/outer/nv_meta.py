"""Time and instrument projection only. Does not accept arbitrary columns or URLs."""
from nv_base import *
BASE='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
ALLOWED={'recno,BJD,Inst','recno,BJD','recno,JD'}
def allowed(code):
    path=D/'time_lock.json'
    if dig(path)!=code:raise ValueError('time-stage allocation')
    for name,h in json.loads(path.read_bytes())['files'].items():
        p=Path(name)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('locked dependency '+name)
    rows=read(D/'tables.csv')
    if len(rows)!=15 or len({r['host']for r in rows})!=13:raise ValueError('roster')
    banned=json.loads((D/'exclusions.json').read_bytes())
    for r in rows:
        if r['host']==banned['target']or r['tic']==banned['tic']or r['fields']not in ALLOWED:raise ValueError('forbidden target or metadata')
        if not r['path'].startswith('J/')or r['stamp']not in ('BJD','JD'):raise ValueError(r['id'])
    return rows
def check(r,b):
    fields=r['fields'].split(',')
    lines=[s for s in b.decode('utf8',errors='replace').splitlines()if s.strip()and not s.startswith('#')]
    if len(lines)<3 or lines[0].split('\t')!=fields:raise ValueError('projected schema')
    start=next((j for j,x in enumerate(lines)if re.fullmatch(r'[\-\s]+',x)),None)
    if start is None:raise ValueError('separator')
    data=[];seen=set()
    for row in lines[start+1:]:
        vs=[x.strip()for x in row.split('\t')]
        if len(vs)!=len(fields):raise ValueError('column count')
        x=dict(zip(fields,vs));dt=float(x[r['stamp']]);t=dt+int(r['offset'])
        if not 2450000<=t<2462000:raise ValueError('epoch scale')
        no=int(x['recno'])
        if no in seen:raise ValueError('duplicate')
        seen.add(no)
        z=x.get('Inst',r['facility'])
        if not z or len(z)>32:raise ValueError('facility')
        data.append(dict(id=r['id'],recno=no,raw_time=x[r['stamp']],time_jd=round(t,10),instrument=z))
    if len(data)!=int(r['expected']):raise ValueError('row count')
    return data
def run(code):
    rows=allowed(code);folder=D/'time';folder.mkdir(exist_ok=True)
    for r in rows:
        dest=folder/(r['id']+'.csv');receipt=folder/(r['id']+'.json')
        if dest.is_file()and receipt.is_file():
            if json.loads(receipt.read_bytes())['extracted']!=dig(dest):raise ValueError('modified metadata')
            continue
        d,b=get(BASE,{'-source':r['path'],'-out':r['fields'],'-out.max':str(int(r['expected'])+1)},45)
        d.update(lock=code,id=r['id'],host=r['host'])
        try:
            if d.get('status')!=200:raise ValueError('metadata retrieval')
            a=check(r,b);write(dest,a);d['extracted']=dig(dest)
            print(r['id'],r['host'],len(a),Counter(x['instrument']for x in a),flush=True)
        except Exception as e:
            d['failure']=str(e)if type(e)is ValueError and len(str(e))<32 else type(e).__name__
            print(r['id'],'failed',d['failure'],flush=True)
        jwrite(receipt,d)
        if d.get('status')==429:break
        time.sleep(1.4)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
