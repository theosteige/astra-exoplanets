"""Whitelisted discovery projections only, following a successful date-only dry run."""
from qr_select import *
DATA={'q00':['RV','e_RV'],'q01':['RV','e_RV','dLw','CRX','FWHM','BIS','Halpha'],'q05':['DRV','e_DRV','BIS','Halpha','Sindex','FWHM','Contrast']}
INST={'q00':'IRD','q01':'HARPS-N','q05':'SOPHIE'}
def registered(code):
    f=Q/'allocation.json'
    if dig(f)!=code:raise ValueError('allocation digest')
    for k,h in json.loads(f.read_bytes())['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('locked dependency '+k)
    tables=authorized(CODE);a=read(Q/'parts.csv')
    assert len(a)==2365 and Counter(x['role']for x in a)==dict(discovery=210,reserve=124,exclude=2031)
    labels={(x['id'],str(x['recno'])):x for x in epoch_rows()}
    if len(labels)!=len(a):raise ValueError('time map')
    for z in a:
        row=labels.pop((z['id'],z['recno']))
        if row['raw_time']!=z['raw_time']or row['instrument']!=z['instrument']or row['host']!=z['host']:raise ValueError('labels')
        if z['role']!='exclude' and(z['fresh']!='1'or num(z['nearest_days'])<=.6):raise ValueError('prior night')
    if labels:raise ValueError('missing any')
    probes={z['id']:z for z in json.loads((Q/'selectors.json').read_bytes())}
    out=[]
    for r in tables:
        k=r['id'];x=subset(r,'discovery')
        if k not in DATA:
            if len(x):raise ValueError('additional table')
            continue
        if {t['instrument']for t in x}!={INST[k]}or len(x)!=dict(q00=82,q01=44,q05=84)[k]:raise ValueError('roster')
        u={t['group']for t in x}
        if u&{t['group']for t in a if t['host']==r['host']and t['role']!='discovery'}:raise ValueError('night overlap')
        spec=expression(x)
        if probes[k]['filter']!=spec or probes[k]['n']!=len(x):raise ValueError('dry run')
        out.append((r,x,spec))
    assert len(out)==3
    return out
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
    roster=registered(code);out=Q/'discovery';out.mkdir(exist_ok=True)
    for r,desired,spec in roster:request(r,desired,spec,code,out)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
