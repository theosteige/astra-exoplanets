"""Public catalog descriptions and citation metadata only, with no table-level data or observations."""
from nv_base import *
XM=Path('xm')
def reg(tag,fields,stmt,service='https://dc.g-vo.org/tap/sync',count=1700):
    dest=XM/(tag+'.csv.gz');meta=XM/(tag+'.json')
    if meta.exists():return read(dest) if dest.exists() else []
    sql='SELECT TOP '+str(count)+' '+','.join(fields)+' FROM '+stmt
    if not re.match('(?:rr[.]|TAP_SCHEMA[.])',stmt):raise ValueError('registry only')
    m,b=get(service,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),50)
    if m.get('status')!=200:m.update(message=b.decode(errors='ignore')[:680])
    if m.get('status')==429:raise RuntimeError('cooldown')
    rows=[]
    if m.get('status')==200 and b.strip() and not b.strip().startswith(b'<'):
        rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if any(set(k)!=set(fields)for k in rows):raise ValueError('shape')
        if rows:write(dest,rows);m.update(n=len(rows),output=dig(dest))
    print(tag,m.get('status',m.get('error')),len(rows),flush=True)
    jwrite(meta,m)
    return rows
def run():
    XM.mkdir(exist_ok=True)
    cols=reg('reg_cols2',['column_name','description'],"TAP_SCHEMA.columns WHERE table_name='rr.res_table'",count=64)
    print([q['column_name'] for q in cols],flush=True)
    if not cols:return
    names=['ivoid','table_name','table_description']
    if not set(names).issubset({x['column_name']for x in cols}):return
    for tag,terms in [('reg_opt',['%maroon-x%','%MAROONX%','%HPF%','%subaru/ird%','%IRD RV%','%habitable%planet finder%','%infrared doppler%','%radial velocities%IRD%','%IRD radial%', '%radial velocities%IRD %']),('reg_more',['%CARMENES%','%HARPS-N%','%EXPRES %','%SPIRou%','%PFS radial%','%subaru HDS%','%hides%radial%','%radial velocities%hides%','%NIRPS%','%KPF%radial%'])]:
        clause=' OR '.join("1=ivo_nocasematch(table_description,'"+x+"')"for x in terms)
        time.sleep(1)
        res=reg(tag,names,"rr.res_table WHERE ("+clause+")")
        for x in res[:8]:print(' ',x['table_name'],(x['table_description']or '')[:90])
if __name__=='__main__':run()
