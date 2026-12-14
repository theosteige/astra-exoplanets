"""Public inventory, metadata-only named and 400 arcsec sky guards for remaining two-minute hosts."""
from tr_guard import *
from hx_audit import NAMES,POSNS,tables
L=Path('latecool')
def confirm():
    if (L/'allocation.json').exists()or(L/'time_lock.json').exists():raise ValueError('sealed')
    L.mkdir(exist_ok=True)
def hosts():
    t=read(U/'matched.csv.gz');r=[x for x in t if int(x['n_2m'])>=2]
    if set(x['tic']for x in r)!={'24108819','315520433','62301521','326160197'}:raise ValueError('roster')
    return r
def audit():
    confirm();pa.set_cpu_count(1);pa.set_io_thread_count(1);a=hosts();n=len(a)
    names=[]
    for t in a:
        tag=labels_only(t)|{idstring('2MASS J'+t['tm']),idstring('J'+t['tm']),idstring(t['tm'])}
        if t['tic']=='24108819':tag.update(map(idstring,['LHS 3154','J16063+408','LHS3154 b']))
        names.append(tag)
    epochs=[1997.,2000.,2005.,2010.,2015.,2016.,2020.,2024.,2027.]
    xyz=np.vstack([[pos(t,y)for t in a]for y in epochs])
    hits=[];records=[]
    def scan(label,rows,origin=''):
        tags=set();pts=[];nt=0;hh=hashlib.sha256()
        for x in rows:
            c=labels_only(x);p=coords(x);u=track(x,p)if p is not None else[]
            tags.update(c);pts.extend(u);nt+=1
            hh.update(json.dumps([sorted(c),[k.tolist()for k in u]]).encode())
        d=cKDTree(pts).query(xyz)[0].reshape(len(epochs),n).min(axis=0)*206265. if pts else np.full(n,np.inf)
        count=0
        for z,j in zip(a,range(n)):
            common=tags&names[j];name_hit=[x for x in names[j]if len(x)>5 and x in origin]
            if not common and not name_hit and d[j]>400.:continue
            count+=1;hits.append(dict(tic=z['tic'],bank=label,ids=' '.join(sorted(common)),from_name=' '.join(name_hit),sep=round(d[j],4)if np.isfinite(d[j])else''))
        records.append(dict(bank=label,rows=nt,positions=len(pts),closest=round(float(min(d)),5),hits=count,projection=hh.hexdigest()))
    for scope,f in tables():
        keep=[k for k in NAMES+POSNS if k in columns(f)]
        data=fieldlist(f,keep)if keep else []
        scan(scope+'/'+f.name,data,idstring(f.stem))
    print('checked primary',len(records),len(hits),flush=True)
    for bank in ['rv_neon','rv_coord','rv_infrared']:
        for f in sorted((Path('..')/bank/'predictions').glob('frozen*.json')):
            rows=json.loads(f.read_bytes())['predictions'];scan(bank+'-pred/'+f.name,rows)
    for bank in ['rv_south','rv_neid']:
        p=Path('..')/bank/'protocol/protocol_and_split_lock.json';z=json.loads(p.read_bytes())
        for k,data in [('targets',z['targets']),('excluded',z.get('exclusions_pre_rv',z.get('pre_rv_exclusions')))]:
            scan(bank+'-'+k,[{key:x[key]for key in NAMES+POSNS if key in x}for x in data])
    for f in ('trappists/stars.csv','trappists/fresh.csv','redcounts/incremental.csv'):
        if f.endswith('incremental.csv'):
            rows=[dict(source_id=k)for r in read(f)for k in r['blocked'].split()]
        else:rows=read(f)
        scan(f,rows)
    for bank in ['mearth/active.csv.gz','mearth/stars.csv.gz','north/hosts.csv.gz','quiet/hosts.csv','pfs/hosts.csv','kpf/hosts.csv','hires25/priority.csv','nirps/scope.csv','uves/identities.csv']:
        q=Path(bank);fields=[f for f in NAMES+POSNS if f in columns(q)];scan(bank,fieldlist(q,fields))
    write(L/'sources.csv.gz',records);jwrite(L/'hits.json',dict(utc=now(),matches=hits,n=len(records),scope=dig(U/'matched.csv.gz'),release=dig(L/'sources.csv.gz')))
    print('matched',len(records),len(hits),[(x['tic'],x['bank'],x['sep'])for x in hits[:17]])
if __name__=='__main__':audit()
