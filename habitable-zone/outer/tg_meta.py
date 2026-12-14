"""Position-only survey. Do not display/extract observation epochs or photometry."""
from pathlib import Path
from collections import Counter
import hashlib,os,gzip,math,json
import pyarrow.parquet as pq
OUT=Path('teeg')
STAR={'Tee':(43.26964247679057,16.86437381897744),'GJ4333':(350.40604,17.29039)}
def match(a,b,rad=240.):
    if a is None or b is None:return
    for name,(x,y)in STAR.items():
        if abs(b-y)<=rad/3600 and math.hypot(math.remainder(a-x,360)*.956,b-y)*3600<=rad:return name
def coord(x,y):
    h,m,s=map(float,x.split(':'));d,n,q=map(float,y.lstrip('+-').split(':'))
    return 15.*(h+m/60.+s/3600.),(-1. if y[0]=='-'else 1.)*(d+n/60.+q/3600.)
def run():
    files={};tab={s:dict(cheops=0,irac=0,jwst=0,tess_2min=[])for s in STAR}
    def read(p):
        p=Path(p);b=p.read_bytes();files[str(p)]=hashlib.sha256(b).hexdigest()
        return gzip.decompress(b)
    d=json.loads(read('kbridge/metadata/cheops_visits.json.gz'))
    for a,b in zip(d['ra_deg'],d['dec_deg']):
        if name:=match(a,b):tab[name]['cheops']+=1
    visit={s:set()for s in STAR}
    for inst in ('Nirspec','Niriss','Nircam','Miri'):
        for r in json.loads(read('infr/jwst_'+inst+'.json.gz'))['data']:
            if name:=match(r['targ_ra'],r['targ_dec']):visit[name].add(r['visit_id'])
    for s in STAR:tab[s]['jwst']=len(visit[s])
    for row in read('infr/spitzer_obslog.txt.gz').decode('latin-1').splitlines()[42:]:
        if not row.strip():continue
        try:a,b=coord(row[26:37],row[39:51])
        except ValueError:continue
        if (name:=match(a,b)) and 'irac'in row[84:103]:tab[name]['irac']+=1
    path=Path(os.environ['HIST'])/'data/index/targets.parquet'
    files[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
    rows=pq.read_table(path,columns=['tic','n','tmag','ra','dec'],filters=[('dec','>',16.78),('dec','<',17.39)],use_threads=False).to_pylist()
    for q in rows:
        if name:=match(q['ra'],q['dec']):tab[name]['tess_2min'].append(q)
    out=dict(center=STAR,unit='degrees',radius_arcsec=240.,hits=tab,inputs=files)
    (OUT/'space.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');print(tab)
if __name__=='__main__':run()
