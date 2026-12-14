"""LHS 3154 public candidate references and TESS-sector geometry, no epoch or object files."""
from ll_guard import *
HOST=24108819
def public():
    confirm();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    t=next(x for x in hosts()if x['tic']==str(HOST));g=H/'data/index';a=H/'results'
    q=pq.read_table(g/'local.parquet',columns='tic n secmin secmax tmag ntce known external transit_hosts eumemic tschudi sep source_id ra16 dec16 parallax'.split(),filters=[('tic','=',HOST)],use_threads=False).to_pylist()
    if len(q)!=1 or str(q[0]['source_id'])!=t['source_id']:raise ValueError('cross-identification')
    products=[]
    for p in sorted(g.glob('s????.parquet')):
        rows=pq.read_table(p,columns=['tic','sector','release'],filters=[('tic','=',HOST)],use_threads=False).to_pylist()
        products.extend(rows)
    if sorted(r['sector']for r in products)!=sorted(set(r['sector']for r in products)):raise ValueError('sector count')
    sources=[];matches=[]
    for p,pk,cols in [(a/'known.csv','tic','pl_name status pl_orbper'),(a/'ps_compact.csv','tic','pl_name hostname pl_orbper st_teff st_mass st_rad sy_tmag gaia_dr3_id'),(H/'ref/exo_toi.dat','TIC ID','TOI'),(H/'ref/exo_ctoi.dat','TIC ID','CTOI')]:
        r=fieldlist(p,[pk]+cols.split());u=[x for x in r if x[pk]==str(HOST)]
        sources.append(dict(name=p.name,n=len(r),source=dig(p),matched=u))
    gl=[x for x in read('redcounts/coverage.csv.gz')if x['source_id']==t['source_id']]
    ea=json.loads((L/'public/24108819/exofop.json').read_bytes())
    periods=[dict(label=x.get('name'),toi=x.get('toi'),period=x.get('per'))for x in ea['planet_parameters']]
    jwrite(L/'lhs.json',dict(utc=now(),star=t,source=q[0],sectors=products,catalogues=sources,exo=periods,red=gl))
    print('sectors',[(r['sector'],r['release'])for r in products],'known',[len(i['matched'])for i in sources],'FOP',periods,flush=True)
def tess():
    confirm()
    if (L/'mast.json').exists():raise FileExistsError('TESS match')
    d=json.loads((L/'lhs.json').read_bytes());t=d['star']
    a,b,pmra,pmdec=[num(t[k])for k in ['ra16','dec16','pmra','pmdec']]
    args=dict(ra='%.8f'%(a+pmra*7./3.6e6/np.cos(np.radians(b))),dec='%.8f'%(b+pmdec*7./3.6e6))
    url='https://mast.stsci.edu/tesscut/api/v0.1/sector'
    info=dict(utc=now(),url=url,query=args)
    try:
        r=requests.get(url,params=args,timeout=(20,45));info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
        if r.status_code==200:
            data=[{k:q[k]for k in ('sector','camera','ccd')}for q in r.json()['results']]
            info['geometry']=data;print('geometric',data)
    except requests.RequestException as e:info['error']=type(e).__name__
    jwrite(L/'mast.json',info)
if __name__=='__main__':public();tess()
