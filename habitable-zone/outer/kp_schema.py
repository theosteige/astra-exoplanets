"""Read only the KOA TAP dictionary and aggregate program counts."""
from nv_base import *
P=Path('kpf')
TAP='https://koa.ipac.caltech.edu/TAP/sync'
def query(q,timeout=40):
    d,b=get(TAP,{'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout)
    if d.get('status')==429:raise RuntimeError('rate limited')
    if d.get('status')!=200 or b.strip()[:1]==b'<':
        print('TAP error',d.get('status'),b[:175]);return d,[]
    v=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    return d,[{k.lower():y for k,y in x.items()}for x in v]
def run():
    for tag,q in [('tables',"SELECT table_name,description FROM TAP_SCHEMA.tables WHERE lower(table_name) like '%kpf%'"),
                  ('columns',"SELECT table_name,column_name,description,datatype FROM TAP_SCHEMA.columns WHERE lower(table_name) like '%kpf%'")]:
        f=P/(tag+'.csv')
        if f.is_file():continue
        meta,data=query(q)
        if data:
            write(f,data);meta.update(extracted=dig(f))
            print(tag,len(data),list({x['table_name']for x in data}),','.join(x.get('column_name','')for x in data)[:400],flush=True)
        jwrite(f.with_suffix('.json'),meta);time.sleep(1.2)
if __name__=='__main__':run()
