"""Early KIC/TIC priority audit with hash-checked full-table NEA snapshots.
No access to reserve data. For a survivor, repeat the live TAP query before
assigning any novelty claim. ExoFOP files are itemized for manual review.
"""
from pathlib import Path
import csv,sys,json,hashlib,gzip,io,types
from collections import defaultdict
import temper_tic as tt
from temper_tic import records,p,t,batch,FunctionType
def read_snapshots():
    db={}
    for table in ['toi','ps']:
        f=p.ca.PREV/'ref'/('nasa_'+table+'.dat')
        meta=json.loads(f.with_suffix('.json').read_bytes());b=f.read_bytes()
        assert meta['status']==200 and hashlib.sha256(b).hexdigest()==meta['sha256']
        tab=defaultdict(list)
        for row in csv.DictReader(io.StringIO(b.decode())):
            s=(row['tid'] if table=='toi' else row['tic_id']).strip().removeprefix('TIC ').strip()
            if s:tab[int(s)].append({k:row.get(k)for k in ['tid','toi','tfopwg_disp','pl_name','hostname','pl_orbper','tic_id'] if k in row})
        assert len(tab)>2800
        db[table+'.csv']=(dict(meta,mode='TIC filter of full toi or pscomppars export',n_tic=len(tab)),tab)
    return db
def identity(r):
    out=tt.cone(r)
    tic=out['tic'];d=records.R/str(tic)
    url=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}'
    out['source']={}
    for name,u in [('exofop.json',url+'&json'),('exofop.html.gz',url)]:
        b=records.fetch(d/name,u)
        m=json.loads((d/(name+'.meta')).read_bytes())
        assert b and hashlib.sha256(b).hexdigest()==m['sha256']
        out['source'][name]=m
    doc=json.loads((d/'exofop.json').read_bytes())
    out['aliases']=doc['basic_info']['star_names']
    assert str(r.KIC) in out['aliases'] or (out['nearest']['2MASS'] and out['nearest']['2MASS'] in out['aliases']),out
    out['tag_fields']={n:v for n,v in doc.items()if 'tag'in n.lower() or 'community'in n.lower()}
    out['planet_rows']=len(doc.get('planet_parameters',[]))
    out['files']=[{a:q.get(a)for a in ['fid','ftag','ftype','fname','fdesc','fplname','ftoi']} for q in doc.get('files',[])]
    for name,(m,data) in snapshots.items():
        out['source'][name]=m
        out[name+'_rows']=len(data.get(tic,[]))
        out[name+'_matches']=data.get(tic,[])
    return out
def process(name,first,last):
    global snapshots
    snapshots=read_snapshots()
    def helper(dst,url):raise RuntimeError('VizieR disabled for this route')
    resolver=types.SimpleNamespace(safe=identity,fetch=helper)
    fn=FunctionType(batch.prepare.__code__,{**vars(batch),'ident':resolver})
    fn(name,first,last)
    if (p.C/name/'identities.json').exists():
        t.write(p.C/name/'resolver.json',{n:p.hashf(Path(__file__).with_name(n)) for n in ['temper_bulk.py','temper_tic.py','temper_batch.py','catalog_audit.py','public_records.py']})
if __name__=='__main__':process(sys.argv[1],*map(int,sys.argv[2:4]))
