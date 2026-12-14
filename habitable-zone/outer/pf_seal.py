from pf_times import *
def run():
    f=F/'time_lock.json'
    if f.exists():raise FileExistsError
    assert not any(x['block']=='1'for x in read(F/'guards.csv'))
    a=[]
    for h in read(F/'hosts.csv'):
        source='teske'if h['tag'].isdigit()else 'feng'
        path,fields,key,stamp,offset=TABLES[source]
        a.append(dict(id=h['id'],host=h['host'],tic=h['tic'],source=source,path=path,tag=h['tag'],key=key,fields=fields,stamp=stamp,offset=offset,expected=h['published_total'],primary=h['primary']))
    write(F/'tables.csv',a)
    fs=set(Path('.').glob('pf_*.py'))
    fs.update(Path(k)for k in ['PF_TIME.md','nv_base.py','nv_viz.py','nv_guard.py','nv_meta.py','nv_roster.py','nv_schema.py','qr_prior.py','qr_viz.py','qr_nasa.py','nv_disjoint.py','quiet/refs.csv.gz','quiet/defaults.csv.gz'])
    fs.update(p for p in F.iterdir()if p.is_file()and p.suffix in ('.csv','.json','.gz','.jsonl'))
    jwrite(f,dict(utc=now(),role='APF and PFS projected dates and identity only. No measurements.',files={str(p):dig(p)for p in sorted(fs)}))
    code=dig(f);rows=authorize(code)
    print(code,len(fs),sum(p.stat().st_size for p in fs),sum(int(r['expected'])for r in rows))
if __name__=='__main__':run()
