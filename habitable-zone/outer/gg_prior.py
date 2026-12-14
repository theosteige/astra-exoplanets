"""GJ 649 catalog, static masks and exact label matches across former releases. No timestamps."""
from gp_aliases import norm,angle,pq
from nv_base import *
from pathlib import Path
import pyarrow as pa,pyarrow.csv as pc
U=Path('harpn649');R=Path('..')
def main():
    out=U/'provenance.json'
    if out.exists()or (U/'time_lock.json').exists():raise ValueError('closed')
    s,=read(U/'stars.csv')
    aliases={norm(x)for x in s['aliases'].split('|')+json.loads((U/'raw_metadata.json').read_bytes())['labels'].split(',')}
    tests=[]
    for name,columns,ra,dec in [('dace_harpn_meta','target_name target_catname ra_deg dec_deg','ra_deg','dec_deg'),('hades_stellar_params','Target SName ra dec','ra','dec')]:
        file=R/'rv_coord/data'/(name+'.parquet')
        d=pq.read_table(file,columns=columns.split(),use_threads=False)
        coords=np.array([d[k].to_numpy()for k in [ra,dec]],float)
        dis=np.nanmin(np.stack([angle(s,*coords,y)for y in (1991.25,2000.,2014.,2016.,2021.,2026.)]),axis=0)
        labels={norm(x)for col in columns.split()[:2]for x in d[col].unique().to_pylist()}
        if labels&aliases or np.nanmin(dis)<400.:raise ValueError('HN conflict')
        tests.append(dict(source=str(file),columns=columns,n=len(d),minimum=float(np.nanmin(dis)),matched=sorted(labels&aliases),sha=sha(json.dumps(d.to_pydict(),sort_keys=True,default=str).encode())))
    seen=[]
    for path in sorted(Path('../rv_coord/locks').glob('*.json')):
        match=[]
        def inspect(x):
            if isinstance(x,list):
                for c in x:inspect(c)
            if isinstance(x,dict):
                if any(isinstance(z,str)and norm(z)in aliases for z in x.values()):match.append({k:v for k,v in x.items()if k in ('CPS','SimbadName','mass','rad','teff','n_ep1_meta','n_ep2_meta','ep2_insts','p_hz_in_opt','p_hz_out_opt','split_bjd')})
                else:
                    for c in x.values():inspect(c)
        inspect(json.loads(path.read_bytes()))
        seen.append(dict(name=path.name,digest=dig(path),matches=match))
    if sum(len(x['matches'])for x in seen)!=1:raise ValueError('prior registry')
    ep1=next(x['matches'][0]for x in seen if x['matches'])
    if ep1['CPS']!='hip83043':raise ValueError('source')
    cols='carmenes_id star prior_tic n_known_planets n_nights span_days P_cand glob_max_P known_flag glob_alias prot_flag alias_flag'.split()
    path=R/'rv_neon/reports/carmenes_hz_candidates_all.csv'
    t=pc.read_csv(path,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={k:pa.string()for k in cols}))
    controls=[x for x in t.to_pylist()if x['carmenes_id']=='J16581+257']
    if len(controls)!=2:raise ValueError('earlier features')
    filenames=[]
    for parent in (R/'rv_coord/data',R/'rv_infrared/data',R/'rv_neon/data'):
        for c in parent.rglob('*'):
            if c.is_file()and any(len(q)>=5 and q in norm(c.stem)for q in aliases):filenames.append(str(c))
    glob=re.compile(rb'677[/._]A122|677A[.]{1,3}122|/mjump|HARPS[ -]?N\s+.{0,45}(?:[Gg][lj]\s*649|83043|J16581[+]257|BD[+]25[ ]*3173)',re.I)
    results=[]
    for label,folder in [('legacy-src',H/'src'),('legacy-reports',H/'reports'),('career-A',R/'rv_coord/scripts'),('career-B',R/'rv_neon/scripts'),('career-C',R/'rv_infrared/scripts')]:
        n=0;hits=[];hh=hashlib.sha256()
        for p in sorted(folder.rglob('*')):
            if p.is_file()and p.suffix in ('.py','.md','.json','.txt')and p.stat().st_size<=8*1024**2:
                b=p.read_bytes();n+=1;hh.update(hashlib.sha256(b).digest())
                if glob.search(b):hits.append(str(p.relative_to(folder)))
        results.append(dict(label=label,files=n,aggregate=hh.hexdigest(),hits=hits))
    jwrite(out,dict(utc=now(),aliases=sorted(aliases),avoid=tests,roles=seen,previous=controls,prior_files=filenames,script_search=results))
    print('Static',tests,ep1,filenames,[(x['files'],x['hits'][:4])for x in results])
if __name__=='__main__':main()
