"""Cross-identifications, sector-only geometry and published identifiers for the inner-host survey."""
from ih_catalog import *
import prior_art
MAIN=[219780306,207492082,322391844,12652442,428238233]
CTR=[332657786,443823169,92226327]
def roster():
    z={int(t['tic']):t for t in read(Y/'power.csv')if int(t['tic'])in MAIN}
    if set(z)!=set(MAIN):raise ValueError('scope')
    return z
def static_guard():
    if (Y/'allocation.json').exists():raise ValueError('sealed')
def pre():
    static_guard()
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    source=H/'data/index/local.parquet'
    fields='tic source_id ra16 dec16 pmra pmdec ruwe ipd_frac_multi_peak ntce name_2mass tmag sep parallax phot_g_mean_mag gcns_prob'.split()
    a=pq.read_table(source,columns=fields,filters=[('tic','in',MAIN)],use_threads=False).to_pylist()
    if len(a)!=5:raise ValueError('source')
    v=roster()
    for r in a:
        t=v[int(r['tic'])]
        if str(r['source_id'])!=t['gaia'].split()[-1]or t['guard']or num(r['sep'])>1.:raise ValueError('identity')
    write(Y/'identity.csv',sorted(a,key=lambda x:x['tic']))
    f=H/'data/index/events.parquet'
    projected=['tceid','tic','period','period_err','table']
    b=pq.read_table(f,columns=projected,filters=[('tic','in',MAIN)],use_threads=False).to_pylist()
    if len(b)!=sum(t['ntce']for t in a):raise ValueError('public TCE consistency')
    write(Y/'tce.csv',b)
    jwrite(Y/'sources_ref.json',dict(index_sha256=dig(source),columns=fields,publication_sha256=dig(f),public_columns=projected,
         reviewed_exclusions=['Proxima Centauri, public TCEs from nominal reserves and severe flare/multiplicity risk','GJ 887, prior reported HZ signal and low expected event count','Gl 725 A, bright stellar companion']))
    print('NASA+GCNS matched',len(a),'published TCE',[(t['tic'],t['period'])for t in b])
def get_meta():
    static_guard()
    loc=Y/'metadata';loc.mkdir(exist_ok=True)
    prior_art.root=Y/'public'
    # No links to measurements, follow-up files or candidate ephemeris tables.
    prior_art.linked=lambda *args:[]
    for r in read(Y/'identity.csv'):
        tic=int(r['tic']);t=roster()[tic]
        print(t['host'],flush=True)
        for trial in [1,2]:
            try:
                prior_art.check(tic,t['host']);break
            except (json.JSONDecodeError,requests.RequestException)as exc:
                print('public metadata failure',tic,trial,type(exc).__name__,flush=True)
                if trial==1:time.sleep(8.)
        ra,de,x,y=[num(r[k])for k in ('ra16','dec16','pmra','pmdec')]
        for k in ['neighbors','sectors']:
            f=loc/(str(tic)+'_'+k+'.json')
            if f.exists():continue
            if k=='neighbors':
                req=dict(service='Mast.Catalogs.Tic.Cone',params=dict(ra=round(ra,8),dec=round(de,8),radius=.022),format='json',pagesize=300,page=1)
                u='https://mast.stsci.edu/api/v0/invoke';params=dict(request=json.dumps(req,separators=(',',':')))
            else:
                u='https://mast.stsci.edu/tesscut/api/v0.1/sector';params=dict(ra='%.8f'%(ra+7.*x/3.6e6/np.cos(np.radians(de))),dec='%.8f'%(de+7.*y/3.6e6))
            d,b=get(u,params,45)
            if d.get('status')!=200:raise ValueError('static lookup unavailable')
            q=json.loads(b)
            if k=='sectors':rows=[{z:row[z]for z in ('sector','camera','ccd')}for row in q['results']]
            else:
                if q['status']!='COMPLETE'or len(q['data'])>=300:raise ValueError('cone')
                rows=[{z:row.get(z)for z in ('ID','GAIA','TWOMASS','ra','dec','pmRA','pmDEC','Tmag','rad','mass','Teff','objType','disposition')}for row in q['data']]
            jwrite(f,dict(origin=d,rows=rows))
            print(k,len(rows),flush=True);time.sleep(1.2)
if __name__=='__main__':pre();get_meta()
