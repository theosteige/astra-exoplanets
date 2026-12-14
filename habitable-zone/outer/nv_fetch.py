"""Discovery-only RV data retrieval. Configured record filters must match the signed dry run."""
from nv_select import *
DATA={
 'v00':['RV','e_RV','Theta0','Theta1','Theta2','Theta3','Theta4','Theta5','Theta6','Theta7'],
 'v01':['RV','e_RV'],
 'v02':['RV','e_RV','dlW','e_dlW','dtemp','e_dtemp'],
 'v03':['RVel','e_RVel']}
def registered(code):
    f=D/'allocation.json'
    if dig(f)!=code:raise ValueError('allocation digest')
    for n,h in json.loads(f.read_bytes())['files'].items():
        p=Path(n)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError(n)
    tables=allowed(LOCK)[:4];allrows=read(D/'parts.csv');probes={z['id']:z for z in json.loads((D/'selectors.json').read_bytes())}
    rv=[]
    for r in tables:
        v=r['id'];meta=readmeta(r);p=[z for z in allrows if z['id']==v];x=subset(r,'discovery')
        if len(p)!=len(meta) or any(any(t[k]!=s[k]for k in t)for t,s in zip(meta,p)):raise ValueError('time labels')
        if {t['group']for t in x}&{t['group']for t in p if t['role']!='discovery'}:raise ValueError('night overlap')
        spec=expression(x)
        if spec!=probes[v]['filter']or len(x)!=probes[v]['n']:raise ValueError('selector mismatch')
        if {t['instrument']for t in x}!={dict(v00='HARPSN',v01='Keck/KPF',v02='SPIRou',v03='SPIRou')[v]}:raise ValueError('instrument')
        rv.append((r,x,spec))
    if sum(len(q[1])for q in rv)!=306:raise ValueError('unexpected total')
    return rv
def projected(content,fields,desired):
    lines=[s for s in content.decode('utf-8',errors='replace').splitlines()if s.strip()and not s.startswith('#')]
    if not lines or lines[0].split('\t')!=fields:raise ValueError('schema')
    start=next((j for j,x in enumerate(lines)if re.fullmatch(r'[\-\s]+',x)),None)
    if start is None:raise ValueError('separator')
    tab=[];old={x['recno']:x for x in desired}
    for row in lines[start+1:]:
        vv=[x.strip()for x in row.split('\t')]
        if len(vv)!=len(fields):raise ValueError('columns')
        d=dict(zip(fields,vv))
        if d['recno']not in old:raise ValueError('unexpected row')
        m=old.pop(d['recno'])
        if d.get('BJD',d.get('JD'))!=m['raw_time']or d.get('Inst',m['instrument'])!=m['instrument']:raise ValueError('metadata mismatch')
        tab.append(d)
    if old:raise ValueError('missing records')
    return tab
def request(r,desired,spec,code,out):
    q=r['id'];dest=out/(q+'.csv');receipt=out/(q+'.json')
    fields=r['fields'].split(',')+DATA[q]
    if dest.is_file()and receipt.is_file():
        z=json.loads(receipt.read_bytes())
        if z.get('allocation')!=code or z.get('extracted')!=dig(dest):raise ValueError('cached discovery')
        return
    opts={'-source':r['path'],'-out':','.join(fields),'-out.max':str(len(desired)),'recno':spec}
    for j in range(3):
        d,b=get(BASE,opts,50)
        if d.get('status')==429:raise RuntimeError('rate limit')
        if d.get('status')==200 and b.startswith(b'#'):break
        time.sleep(4.+j*3.)
    if d.get('status')!=200:raise RuntimeError('public access')
    tab=projected(b,fields,desired)
    write(dest,tab)
    jwrite(receipt,dict(d,extracted=dig(dest),n=len(tab),allocation=code,table=q,fields=fields))
    print(q,len(tab),'records matched',flush=True)
    time.sleep(1.5)
def run(code):
    roster=registered(code);out=D/'discovery';out.mkdir(exist_ok=True)
    for r,desired,spec in roster:request(r,desired,spec,code,out)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
