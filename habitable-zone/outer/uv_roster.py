"""Static UVES target metadata. No RV summaries, epoch dates or measurements requested."""
from uv_meta import *
BASE='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
CAT=[('b19','table1','recno,Star,ZName,SpType,Vmag,Nobs,_RA,_DE',39),('z09','targets','recno,Name,OName,N,T,SpType,Vmag,d,Mass,pmRA,pmDE,plx,_RA,_DE',41)]
def parse(b,fields,count):
    lines=[t for t in b.decode('utf8',errors='replace').splitlines()if t.strip()and not t.startswith('#')]
    if len(lines)<3 or lines[0].split('\t')!=fields:raise ValueError('schema')
    i=next(i for i,v in enumerate(lines)if re.fullmatch('[\\s-]+',v))
    out=[]
    for line in lines[i+1:]:
        vals=line.split('\t')
        if len(vals)!=len(fields):raise ValueError('nfields')
        out.append({k:v.strip()for k,v in zip(fields,vals)})
    if len(out)!=count:raise ValueError('count')
    return out
def fetch():
    for sid,suffix,fields,n in CAT:
        f=UV/(sid+'.csv');g=UV/(sid+'.json')
        if g.is_file():continue
        path=SOURCES[sid]+'/'+suffix
        schema=json.loads((UV/(sid+'_'+suffix+'_schema.json')).read_bytes())
        cols=fields.split(',')
        if schema['path']!=path or not set(cols)<={q['field']for q in schema['fields']}:raise ValueError('column')
        d,b=get(BASE,{'-source':path,'-out':fields,'-out.max':str(n+1)},35)
        if d.get('status')!=200:raise ValueError('status '+str(d.get('status')))
        a=parse(b,cols,n)
        write(f,a);jwrite(g,dict(d,output=dig(f),rows=n))
        print(sid,n,a[0],flush=True);time.sleep(1.5)
if __name__=='__main__':fetch()
