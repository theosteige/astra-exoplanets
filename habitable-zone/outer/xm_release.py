"""Exact public record selectors and local old-bank CARMENES VIS discovery only."""
from xm_power import *
LOCK=XM/'allocation.json';SRC=XM/'discovery';PROBE=XM/'preflight'
LIVE=[G12,G35,G97,L31]
PUBFIELDS={'g12o':'recno BJD RV e_RV Ha e_Ha Inst RVout Haout','l3154':'recno BJD RV e_RV','l3154i':'recno BJD dLW e_dLW CRX e_CRX IRT1 e_IRT1 IRT2 e_IRT2 IRT3 e_IRT3'}
DRFIELDS='object bjd a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag'.split()
def roles():
    pairs,a=register()
    if read(XM/'provisional.csv.gz')!=[{k:str(s)for k,s in r.items()}for r in a]:raise ValueError('calendar changes')
    for x in a:
        if x['host']not in LIVE:x.update(role='X',reason='insufficient test sensitivity')
    return a
def desired():
    active=roles();d=[x for x in active if x['role']=='D'];r=[x for x in active if x['role']=='R']
    if Counter(v['tag']for v in d)!={'g12o':179,'dr1':295,'l3154':45,'l3154i':45}:raise ValueError('D')
    if Counter(v['tag']for v in r)!={'g12m':81,'x3512':100,'x9773':52,'l3154':22,'l3154i':22}:raise ValueError('R')
    if set((v['tag'],v['id'])for v in d)&set((v['tag'],v['id'])for v in r):raise ValueError('shared')
    if {v['host']for v in d}!=set(LIVE):raise ValueError('hosts')
    return d
def observation_ids(a):
    q=sorted({int(x['id'])for x in a})
    if not q or len(q)!=len(a):raise ValueError('duplicate')
    groups=np.split(q,np.flatnonzero(np.diff(q)>1)+1)
    return ','.join(str(g[0])if len(g)==1 else str(g[0])+'..'+str(g[-1])for g in groups)
def queries():
    records=desired();tools={r['id']:r for r in requests_only()['public']}
    spec=[]
    for tag,keys in PUBFIELDS.items():
        sel=[x for x in records if x['tag']==tag];req=tools[tag]
        if tag=='g12o'and set(x['label']for x in sel)!={'HARPSN_DRS','HARPSN_sBART','CARMENES'}:raise ValueError('ESPRESSO')
        pars={'-source':req['params']['-source'],'recno':observation_ids(sel),'-out.max':str(len(sel)+1)}
        spec.append(dict(tag=tag,n=len(sel),base=BASE,params=pars,metadata=req['params']['-out'].split(','),discovery=keys.split()))
    old={CAR[k]:[x['bjd']for x in records if x['tag']=='dr1'and x['host']==k]for k in [G35,G97]}
    if not all(len(v)==len(set(v))for v in old.values()):raise ValueError('duplicated old')
    return dict(public=spec,old=dict(path='rv_neon/data/carmenes_rvs.parquet',fields=DRFIELDS,dates=old))
def permit(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('incorrect allocation')
    reg=json.loads(LOCK.read_text())
    for name,h in reg['files'].items():
        f=Path(name)
        if not f.resolve().is_relative_to(Path.cwd())or f.is_symlink()or dig(f)!=h:raise ValueError('locked input '+name)
    q=queries()
    if q!=reg['queries']:raise ValueError('selectors')
    return q
def match(tag,data,fields):
    ref={str(x['id']):x for x in desired()if x['tag']==tag}
    if len(data)!=len(ref):raise ValueError('count')
    for row in data:
        if list(row)!=fields or row['recno']not in ref:raise ValueError('projection')
        z=ref.pop(row['recno'])
        if row['BJD']!=z['bjd']or row.get('Inst',z['label'])!=z['label']:raise ValueError('identity mismatch')
    if ref:raise ValueError('missing')
def decode(tag,b,fields):
    lines=[v for v in b.decode('utf8',errors='replace').splitlines()if v.strip()and not v.startswith('#')]
    if not lines or lines[0].split('\t')!=fields:raise ValueError('schema')
    j=next((i for i,x in enumerate(lines)if re.fullmatch(r'[\s-]+',x)),None)
    if j is None:raise ValueError('separator')
    rows=[]
    for line in lines[j+1:]:
        cells=[x.strip()for x in line.split('\t')]
        if len(cells)!=len(fields):raise ValueError('column count')
        rows.append(dict(zip(fields,cells)))
    match(tag,rows,fields);return rows
def checkprobes(code):
    requests=permit(code)['public']
    for r in requests:
        p=PROBE/(r['tag']+'.json');q=json.loads(p.read_text())
        ref=PROBE/(r['tag']+'.csv')
        if q['allocation']!=code or q.get('output')!=dig(ref):raise ValueError('preflight')
        if q['selector']!=r['params']or q['columns']!=r['metadata']:raise ValueError('preflight parameters')
        match(r['tag'],read(ref),r['metadata'])
    return {r['tag']:dig(PROBE/(r['tag']+'.json'))for r in requests}
def authorized(code,receipt):
    p=XM/'confirm.json'
    if p.is_symlink()or dig(p)!=receipt:raise ValueError('second release')
    x=json.loads(p.read_text())
    if x.get('allocation')!=code or x['preflight']!=checkprobes(code):raise ValueError('confirmation')
    return permit(code)
def remote(code,receipt=None):
    if receipt:
        todo=authorized(code,receipt)['public'];root=SRC;mode='discovery'
    else:todo=permit(code)['public'];root=PROBE;mode='metadata'
    root.mkdir(exist_ok=True)
    for z in todo:
        tag=z['tag'];dest=root/(tag+'.csv');note=dest.with_suffix('.json')
        fields=z[mode];params=dict(z['params'],**{'-out':','.join(fields)})
        if note.exists():
            existing=json.loads(note.read_text())
            if existing.get('output')!=dig(dest)or existing['allocation']!=code:raise ValueError('previous receipt')
            match(tag,read(dest),fields);continue
        if dest.exists():raise ValueError('unregistered file')
        record=dict(allocation=code,release=receipt,source=tag,selector=z['params'],columns=fields,attempts=[])
        for j in range(3):
            m,b=get(z['base'],params,60);record['attempts'].append(m)
            if m.get('status')==429:
                record['failure']='cooldown';jwrite(note,record);raise RuntimeError('rate limit')
            if m.get('status')==200 and b.startswith(b'#'):break
            if j<2:time.sleep(5.+5.*j)
        try:
            if m.get('status')!=200:raise ValueError('response')
            rows=decode(tag,b,fields);write(dest,rows);record.update(n=len(rows),output=dig(dest))
        except ValueError as err:
            record['failure']=str(err)[:42];jwrite(note,record);raise
        jwrite(note,record);print(tag,len(rows),mode,flush=True);time.sleep(1.65)
def local_match(a,q):
    if any(list(z)!=q['fields']for z in a):raise ValueError('local fields')
    keys=sorted((z['object'],str(z['bjd']))for z in a)
    if keys!=sorted((star,t)for star,v in q['dates'].items()for t in v):raise ValueError('DR1 timing')
def prior(code,receipt):
    q=authorized(code,receipt)['old']
    root=Path('..');p=root/q['path']
    if p.is_symlink()or not p.resolve().is_relative_to(root.resolve()):raise ValueError('DR1 path')
    SRC.mkdir(exist_ok=True);dest=SRC/'dr1.csv';note=dest.with_suffix('.json')
    if dest.exists()or note.exists():raise ValueError('existing observations')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    where=[[('object','=',obj),('bjd','in',[float(y)for y in days])]for obj,days in q['dates'].items()]
    v=pq.read_table(p,columns=q['fields'],filters=where,use_threads=False).to_pylist()
    local_match(v,q)
    write(dest,v);jwrite(note,dict(allocation=code,release=receipt,utc=now(),source=q['path'],columns=q['fields'],output=dig(dest),n=len(v)))
    print('checked DR1',len(v),flush=True)
def opened(code,receipt):
    v=authorized(code,receipt);out={}
    for name in ['dr1',*PUBFIELDS]:
        f=SRC/(name+'.csv');q=json.loads(f.with_suffix('.json').read_text())
        if q.get('output')!=dig(f)or q.get('allocation')!=code or q.get('release')!=receipt:raise ValueError('D input')
        out[name]=read(f)
        if name=='dr1':local_match(out[name],v['old'])
        else:match(name,out[name],PUBFIELDS[name].split())
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['verify','preflight','local','public','check']);p.add_argument('allocation');p.add_argument('second',nargs='?');args=p.parse_args()
    q=permit(args.allocation)
    if args.mode=='verify':print('PASS',[r['n']for r in q['public']],[len(v)for v in q['old']['dates'].values()])
    elif args.mode=='preflight':remote(args.allocation)
    elif args.mode=='public'and args.second:remote(args.allocation,args.second)
    elif args.mode=='local'and args.second:prior(args.allocation,args.second)
    elif args.mode=='check'and args.second:print('PASS',[(q,len(z))for q,z in opened(args.allocation,args.second).items()])
    else:raise ValueError('second lock required')
