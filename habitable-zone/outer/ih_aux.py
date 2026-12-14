"""Static secondary TIC, Gaia DR3 neighbors and public search declarations."""
from ih_metadata import *
DUP=471012250
def duplicate():
    static_guard();prior_art.root=Y/'public';prior_art.linked=lambda *args:[]
    prior_art.check(DUP,'GJ 4274 duplicate TIC record')
    f=H/'data/index/events.parquet';a=pq.read_table(f,columns=['tceid','tic','period','period_err','table'],filters=[('tic','=',DUP)],use_threads=False).to_pylist()
    sectors=[]
    for p in sorted((H/'data/index').glob('s????.parquet')):sectors.extend(pq.read_table(p,columns=['tic','sector','release'],filters=[('tic','=',DUP)],use_threads=False).to_pylist())
    overlap=[]
    for r in read(Y/'inputs.csv'):
        f=Path(r['group'])if r['group']!='prior-cohorts'else H/'results/search_cohorts.csv'
        if dig(f)!=r['hash']:raise ValueError('historical list changed')
        if DUP in set(pd.read_csv(f,usecols=['tic']).tic):overlap.append(r['group'])
    if overlap or [t['sector']for t in sectors]!=[28,42]:raise ValueError('duplicate overlap')
    jwrite(Y/'secondary.json',dict(tic=DUP,primary=12652442,exposures=sectors,public_tces=a,overlap=overlap))
    print('Duplicate TIC',len(sectors),[t['period']for t in a],flush=True)
def cones():
    static_guard()
    base='https://gea.esac.esa.int/tap-server/tap/sync'
    c=[]
    for t in read(Y/'identity.csv'):
        c.append("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"+t['ra16']+','+t['dec16']+",0.025))")
    qry='SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,duplicated_source,non_single_star FROM gaiadr3.gaia_source WHERE ('+' OR '.join(c)+')'
    out=Y/'neighbors.csv.gz';src=Y/'neighbors.json'
    if not src.exists():
        u,b=get(base,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=qry),80)
        if u.get('status')==200 and b.lower().startswith(b'source_id,ra,dec,'):
            out.write_bytes(gzip.compress(b,mtime=0));u['table']=dig(out)
        jwrite(src,u)
    if not out.exists():raise ValueError('static DR3 request unavailable')
    g=read(out)
    print('DR3',len(g),'targets matched',sum(q['source_id']in{t['source_id']for t in read(Y/'identity.csv')}for q in g))
if __name__=='__main__':duplicate();cones()
