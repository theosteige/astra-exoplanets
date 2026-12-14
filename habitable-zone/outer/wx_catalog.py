"""Aggregate HIRES survey star names, coordinates, duration and record counts only."""
from wx_meta import *
from uv_roster import BASE,parse
from uv_time import chosen
def fetch():
    meta=W/'hires_counts.json';dest=W/'hires_counts.csv.gz'
    if meta.exists()or dest.exists():raise FileExistsError
    names='recno Name Simbad RAJ2000 DEJ2000 Timespan o_RV'.split()
    table=CAT+'/table1';s=json.loads((W/'form_table1.json').read_bytes())
    if table!=s['path']or not set(names)<={q['field']for q in s['fields']}:raise ValueError('schema')
    d,b=get(BASE,{'-source':table,'-out':','.join(names),'-out.max':'1703'},75)
    if d.get('status')!=200:raise ValueError(d.get('status'))
    a=parse(b,names,1702);write(dest,a);jwrite(meta,dict(d,output=dig(dest),fields=names,n=len(a)))
    for r in a:
        if re.search('104432|WOLF *918|G[LJ] *821$|G[LJ] *433$|G[LJ] *357$',r['Name']+' '+r['Simbad'],re.I)or r['Name'].lower() in ['gl433','gl357','hip104432']:print(r)
if __name__=='__main__':fetch()
