"""Complete star-level 2019 HIRES roster. No single-exposure fields."""
from hx_forms import *
from uv_roster import BASE,parse
def dms(value):
    z=value.strip().replace(':',' ').split()
    if len(z)!=3:return np.nan
    return (-1 if z[0].startswith('-')else 1)*(abs(float(z[0]))+float(z[1])/60+float(z[2])/3600)
def retrieve():
    check();source=T19+'/stars';params={'-source':source,'-out':'recno,Name,SName,RAJ2000,DEJ2000,Nobs','-out.max':'1700'}
    path=HXR/'t19.csv.gz';g=HXR/'t19.json';schema=raw(HXR/'form_t19_stars.json');names=params['-out'].split(',')
    if schema['path']!=source or not set(names)<={r['field']for r in schema['fields']}:raise ValueError('schema')
    if not g.exists():
        info,b=get(BASE,params,60)
        if info.get('status')!=200:raise ValueError(info.get('status'))
        q=parse(b,names,1699)
        write(path,q);jwrite(g,dict(info,output=dig(path),n=len(q)))
    if dig(path)!=raw(g)['output']:raise ValueError('aggregate')
    old=read(path);print('T19',len(old),sum(int(q['Nobs'])for q in old));print([(q['Name'],q['Nobs'])for q in old if q['Name']in ['HIP1532','GJ3470']])
    r0=read(HXR/'inventory.csv.gz');co=np.array([vec(num(r['ra0']),num(r['dec0']))for r in r0]);good=[q for q in old if np.isfinite(15*dms(q['RAJ2000'])+dms(q['DEJ2000']))]
    tr=cKDTree(np.array([vec(15*dms(q['RAJ2000']),dms(q['DEJ2000']))for q in good]));d,j=tr.query(co,k=2);d*=206265.
    ans=[];by={r["Name"]:r for r in old};assert len(by)==len(old)
    for i,r in enumerate(r0):
        row=good[j[i,0]];found=d[i,0]<=60.;exact=by.get(r['target_name']); agreement=exact is not None and row['Name']==r['target_name'] and found
        # All 27 positionless stars are retained by exact survey ID.
        if exact is not None:row=exact
        nn=int(row['Nobs'])if found or exact is not None else 0
        ans.append(dict(id=r['id'],name=r['target_name'],label=row['Name']if nn else'',exact=int(exact is not None),same_pointing=int(agreement),nearest_sep=round(d[i,0],3),alt=round(d[i,1],3),n19=nn,n25=int(r['n25']),prev19=int(r['t19_n']),diff=int(r['n25'])-max(nn,int(r['t19_n']),int(r['cls_n']))))
    write(HXR/'t19_union.csv.gz',ans)
    print('updated',sum(x['n19']!=x['prev19']for x in ans))
    print([x for x in ans if x['name']in ['HIP1532','GJ3470']])
if __name__=='__main__':retrieve()
