"""Archive metadata, instrument names and public counts only. No dates or files."""
from gx_schema import *
from co_query import query
GROUND=U/'imaging'
def group(name,cmd,limit=2000):
    safe();GROUND.mkdir(exist_ok=True)
    p=GROUND/(name+'.json');f=GROUND/(name+'.csv.gz')
    if not p.exists():
        info,a=query(cmd,limit,90)
        if a:write(f,a);info['output']=dig(f)
        jwrite(p,info)
    d=json.loads(p.read_bytes())
    if d.get('output')and d['output']!=dig(f):raise ValueError('hash')
    return read(f)if f.exists()else[]
def schema():
    a=group('raw_fields',"SELECT column_name,datatype,description FROM TAP_SCHEMA.columns WHERE table_name='dbo.raw'")
    print('raw',len(a),' '.join(r['column_name']for r in a)[:700],flush=True)
    time.sleep(1.6)
    a=group('published',"SELECT instrument_name,obs_collection,dataproduct_type,count(*) AS n FROM ivoa.ObsCore WHERE instrument_name LIKE 'SPECULOOS%' OR instrument_name LIKE 'TRAPPIST%' OR obs_collection LIKE 'TRAPPIST%' OR obs_collection LIKE 'SPECULOOS%' GROUP BY instrument_name,obs_collection,dataproduct_type")
    print('products',len(a),a[:5])
if __name__=='__main__':schema()
