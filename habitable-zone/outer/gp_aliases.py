"""Source labels, time-free footprints and prior retrieval roles only."""
from nv_base import *
from sj_dates import angle
from pathlib import Path
import pyarrow.parquet as pq
G=Path('gaps');R=Path('..')
def norm(x):return re.sub(r'[^A-Z0-9]','',str(x).upper())
def run():
    if (G/'time_lock.json').exists()or(G/'provenance.json').exists():raise ValueError('sealed')
    s,=read(G/'stars.csv');aliases={norm(z)for z in s['aliases'].split('|')+[s['target_name'],s['hostname']]}
    ext=json.loads(Path('spjoint/public/248027247/metadata.json').read_bytes())['names'];aliases.update(norm(v)for v in ext.split(',') if v.strip())
    tests=[]
    for name,columns,ra,dec in [('dace_harpn_meta','target_name target_catname ra_deg dec_deg','ra_deg','dec_deg'),('hades_stellar_params','Target SName ra dec','ra','dec')]:
        file=R/'rv_coord/data'/(name+'.parquet')
        d=pq.read_table(file,columns=columns.split(),use_threads=False)
        coords=np.array([d[k].to_numpy()for k in [ra,dec]],float)
        dmin=np.nanmin(np.stack([angle(s,*coords,y)for y in (1991.25,2000.,2014.,2016.,2021.,2026.)]),axis=0)
        lab={norm(label)for k in columns.split()[:2] for label in d[k].unique().to_pylist()}
        match=sorted(lab&aliases)
        z=dict(file=str(file),columns=columns,nearest=float(np.nanmin(dmin)),matches=match,neighbors=int(np.sum(dmin<400.)),n=len(d),projection=sha(json.dumps(d.to_pydict(),sort_keys=True,default=str).encode()))
        tests.append(z)
        print(name,z['n'],round(z['nearest'],3),z['neighbors'],match)
    phase=[]
    for abbrev,lock in [('A','prongA_pool_lock.json'),('F','prongF_cls_northern_lock.json')]:
        p=R/'rv_coord/locks'/lock
        payload=json.loads(p.read_bytes())
        selected=[]
        def find(v):
            if isinstance(v,dict):
                if any(isinstance(x,str)and norm(x)in aliases for x in v.values()):selected.append(v)
                else:
                    for val in v.values():find(val)
            if isinstance(v,list):
                for val in v:find(val)
        find(payload)
        if len(selected)!=1:raise ValueError('group '+abbrev)
        phase.append(dict(source=str(p),sha256=dig(p),scope=abbrev,prior=selected[0]))
    p=R/'rv_coord/predictions/frozen_predictions_prongA.json'
    found=[]
    def forecast(v):
        if isinstance(v,dict):
            if v.get('eso_name')=='Gl849':found.append({a:x for a,x in v.items()if a in ('main_id','eso_name','tier','holdout_mode','harps21_mjd_min','period','P_pred','P','note')})
            for x in v.values():forecast(x)
        if isinstance(v,list):
            for x in v:forecast(x)
    forecast(json.loads(p.read_bytes()))
    if len(found)!=1:raise ValueError('forecast')
    matches=[]
    for folder in (R/'rv_coord/data',R/'rv_infrared/data',R/'rv_neon/data'):
        for p0 in folder.rglob('*'):
            if p0.is_file()and any(len(z)>=5 and z in norm(p0.stem)for z in aliases):matches.append(str(p0))
    checks=[]
    patt=re.compile(rb'677[/._]A122|677A[.]{1,3}122|/mjump|HARPS[ -]?N\s+.{0,45}(?:[Gg][lj]\s*849|109388)',re.I)
    for label,folder in [('legacy-src',H/'src'),('legacy-reports',H/'reports'),('career-A',R/'rv_coord/scripts'),('career-B',R/'rv_neon/scripts'),('career-C',R/'rv_infrared/scripts')]:
        v=0;hits=[];h=hashlib.sha256()
        for p0 in sorted(folder.rglob('*')):
            if p0.is_file()and p0.suffix in ('.py','.md','.json','.txt')and p0.stat().st_size<=8*1024**2:
                b=p0.read_bytes();v+=1;h.update(hashlib.sha256(b).digest())
                if patt.search(b):hits.append(str(p0.relative_to(folder)))
        checks.append(dict(role=label,count=v,aggregate=h.hexdigest(),matches=hits))
    jwrite(G/'provenance.json',dict(time=now(),static=tests,aliases=sorted(aliases),scans=checks,roles=phase,control=found,prior_match=matches,prior_prediction=dig(p)))
    print([(z['role'],z['count'],z['matches'][:4])for z in checks]);print('prior labels',matches[:12])
if __name__=='__main__':run()
