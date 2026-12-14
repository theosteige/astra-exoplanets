"""Date-only queries on named host rows of two predetermined survey catalogues."""
from pf_inventory import *
from nv_meta import BASE
TABLES={'feng':('J/ApJS/250/29/table2','recno,Name,BJD,Inst','Name','BJD',0),'teske':('J/ApJS/256/33/table4','recno,TOI,JD,Inst','TOI','JD',2450000)}
def authorize(code):
    f=F/'time_lock.json'
    if dig(f)!=code:raise ValueError('time-lock digest')
    for k,h in json.loads(f.read_bytes())['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('locked file '+k)
    rows=read(F/'tables.csv')
    if len(rows)!=9:raise ValueError('targets')
    for r in rows:
        if (r['path'],r['fields'],r['key'],r['stamp'],int(r['offset']))!=TABLES[r['source']]:raise ValueError('table or columns')
        if r['tag']not in ('GJ687','HIP48714','GJ2056','HIP107772','HIP4845','174','186','260','836'):raise ValueError('source selection')
    return rows
def parse(r,b):
    fields=r['fields'].split(',')
    v=[x for x in b.decode(errors='replace').splitlines()if x.strip() and not x.startswith('#')]
    if not v or v[0].split('\t')!=fields:raise ValueError('schema')
    first=next(i for i,x in enumerate(v)if re.fullmatch(r'[\-\s]+',x))+1
    output=[];seen=set()
    for line in v[first:]:
        row=[x.strip()for x in line.split('\t')]
        if len(row)!=len(fields):raise ValueError('field count')
        q=dict(zip(fields,row));key=int(q['recno'])
        if q[r['key']]!=r['tag']or key in seen:raise ValueError('identity')
        seen.add(key)
        stamp=q[r['stamp']];value=float(stamp)
        offset=int(r['offset'])
        if 2440000<value<2462000:offset=0
        t=offset+value
        if not 2440000<t<2462000 or not q['Inst']:raise ValueError('time or instrument')
        output.append(dict(id=r['id'],tag=r['tag'],recno=key,stamp=stamp,jd=t,offset=offset,inst=q['Inst']))
    if not output or len(output)>int(r['expected']):raise ValueError('unexpected count')
    return output
def request(r):
    opts={'-source':r['path'],'-out':r['fields'],'-out.max':str(1+int(r['expected'])),r['key']:r['tag']}
    for i in range(3):
        d,b=get(BASE,opts,45)
        if d.get('status')==429:raise RuntimeError('rate limit')
        if d.get('status')==200 and b.startswith(b'#'):break
        time.sleep(5.+3*i)
    if d.get('status')!=200:raise RuntimeError('metadata unavailable')
    return d,parse(r,b)
def run(code):
    o=F/'dates';o.mkdir(exist_ok=True)
    for r in authorize(code):
        f=o/(r['id']+'.csv');receipt=f.with_suffix('.json')
        if f.exists()and receipt.exists():
            if dig(f)!=json.loads(receipt.read_bytes())['extracted']:raise ValueError('edited dates')
            continue
        d,z=request(r)
        write(f,z);jwrite(receipt,dict(d,lock=code,extracted=dig(f),n=len(z),expected=int(r['expected'])))
        print(r['host'],len(z),Counter(x['inst']for x in z),flush=True)
        time.sleep(1.35)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
