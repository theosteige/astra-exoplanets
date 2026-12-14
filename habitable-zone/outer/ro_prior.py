"""Static source and alias guard. No exposure clocks or velocity columns."""
from gg_prior import norm,angle,pq,pa,pc
from nv_base import *
from ro_power import RO,QR
R=Path('..')
def csv_fields(path,cols):
    return pc.read_csv(path,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={x:pa.string()for x in cols})).to_pylist()
def build():
    out=RO/'history.json'
    if out.exists()or(RO/'time_lock.json').exists():raise ValueError('sealed')
    stars=read(RO/'stars.csv')
    aliases={s['tic']:{norm(x)for x in s['aliases'].split('|')+json.loads((RO/('id'+s['tic'])/'raw_metadata.json').read_bytes())['labels'].split(',')+[s['tic'],s['source_id']]}for s in stars}
    tests=[]
    for name,columns,ra,dec in [('dace_harpn_meta','target_name target_catname ra_deg dec_deg','ra_deg','dec_deg'),('hades_stellar_params','Target SName ra dec','ra','dec')]:
        file=R/'rv_coord/data'/(name+'.parquet')
        d=pq.read_table(file,columns=columns.split(),use_threads=False)
        coords=np.array([d[k].to_numpy()for k in [ra,dec]],float)
        labels={norm(x)for col in columns.split()[:2]for x in d[col].unique().to_pylist()}
        for s in stars:
            dis=np.nanmin(np.stack([angle(s,*coords,y)for y in (1991.25,2000.,2014.,2016.,2021.,2026.)]),axis=0)
            if labels&aliases[s['tic']] or np.nanmin(dis)<400.:raise ValueError('HN conflict')
            tests.append(dict(tic=s['tic'],source=str(file),columns=columns,n=len(d),minimum=float(np.nanmin(dis)),matched=sorted(labels&aliases[s['tic']]),sha=sha(json.dumps(d.to_pydict(),sort_keys=True,default=str).encode())))
    seen=[]
    files=[*sorted(Path('../rv_coord/locks').glob('*.json')),*[Path('../rv_'+x+'/protocol/protocol_and_split_lock.json')for x in ('south','neid')]]
    for path in files:
        content=path.read_bytes()
        for s in stars:
            match=[]
            def inspect(x):
                if isinstance(x,list):
                    for c in x:inspect(c)
                if isinstance(x,dict):
                    for c in x.values():inspect(c)
                if isinstance(x,(int,str))and norm(x)in aliases[s['tic']]:match.append(norm(x))
            inspect(json.loads(content))
            seen.append(dict(tic=s['tic'],name=str(path),digest=dig(path),matches=sorted(set(match))))
    path=H/'results/rv_search/forecast/peaks.csv';cols='tic name flag p reduction mode prior_period prior_name'.split()
    old=[r for r in csv_fields(path,cols)if r['tic']in aliases]
    if any(x['tic']!='39554091'for x in old):raise ValueError('other')
    write(RO/'old_periods.csv',old)
    cal=[]
    for f in ('quiet/schema.jsonl',):
        for r in map(json.loads,Path(f).read_text().splitlines()):
            if r['path'].startswith('J/A+A/705/A252/'):
                cal.extend(dict(table=r['path'],**z)for z in r['fields'])
    if not cal:raise ValueError('dictionary')
    write(RO/'dictionary.csv',cal)
    names=[];all_ids=set.union(*aliases.values())
    for parent in (R/'rv_coord/data',R/'rv_infrared/data',R/'rv_neon/data'):
        for c in parent.rglob('*'):
            if c.is_file()and any(len(q)>=5 and q in norm(c.stem)for q in all_ids):names.append(str(c))
    patt=re.compile(rb'705[/._]A252|705A[.]{1,3}252|yararav[1a]|677[/._]A122|677A[.]{1,3}122|/mjump|HARPS[ -]?N\s+.{0,45}(?:[Gg][lj]\s*328|43790|176986|93540|39554091|265373654)',re.I)
    checks=[]
    for code,folder in [('previous-src',H/'src'),('previous-reports',H/'reports'),('coord',R/'rv_coord/scripts'),('neon',R/'rv_neon/scripts'),('infrared',R/'rv_infrared/scripts')]:
        n=0;hits=[];hh=hashlib.sha256()
        for p in sorted(folder.rglob('*')):
            if p.is_file()and p.suffix in ('.py','.md','.json','.txt')and p.stat().st_size<=8*1024**2:
                b=p.read_bytes();n+=1;hh.update(hashlib.sha256(b).digest())
                if patt.search(b):hits.append(str(p.relative_to(folder)))
        checks.append(dict(label=code,files=n,aggregate=hh.hexdigest(),hits=hits))
    jwrite(out,dict(utc=now(),aliases={k:sorted(v)for k,v in aliases.items()},hn=tests,roles=seen,previous_candidates=len(old),old_source_hash=dig(path),previous_files=names,scripts=checks))
    print('HN',[(x['tic'],x['n'],round(x['minimum'],1))for x in tests],'earlier roles',[x['matches']for x in seen if x['matches']],names,[(x['label'],x['hits'][:4])for x in checks])
    print('previous candidate periods',[round(num(x['p']),6)for x in old])
if __name__=='__main__':build()
