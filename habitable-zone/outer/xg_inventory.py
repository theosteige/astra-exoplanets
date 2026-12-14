"""Prospective host census outside the interior-transit and inner-Doppler searches."""
from nv_base import *
from nv_roster import hz
import pandas as pd
import pyarrow as pa,pyarrow.parquet as pq
X=Path('outerrv')
def prepare():
    X.mkdir(exist_ok=True)
    if (X/'allocation.json').exists():raise ValueError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    u=H/'results/host_inventory.csv';used={x['tic']for x in read('innerhosts/hosts.csv.gz')};hashes=[]
    allhosts=read(u)
    selected=[t for t in allhosts if num(t['rad'])<=.62 and num(t['teff'])<=4190 and int(float(t['n']))>=3 and t['tic']not in used]
    for r in read('innerhosts/inputs.csv'):
        f=Path(r['group'])if r['group']!='prior-cohorts'else H/'results/search_cohorts.csv'
        with (gzip.open(f,'rt')if f.suffix=='.gz'else f.open())as g:used.update(t['tic']for t in csv.DictReader(g))
        if dig(f)!=r['hash']:raise ValueError('roster changed')
    q=[t for t in selected if t['tic']not in used]
    m=H/'data/index/local.parquet'
    cols='tic source_id ra16 dec16 pmra pmdec ruwe ipd_frac_multi_peak ntce name_2mass tmag sep parallax phot_g_mean_mag gcns_prob'.split()
    ids=[int(t['tic'])for t in q]
    local=pq.read_table(m,columns=cols,filters=[('tic','in',ids)],use_threads=False).to_pylist()
    rows=[]
    for p in sorted((H/'data/index').glob('s????.parquet')):
        rows.extend(pq.read_table(p,columns=['tic','sector','release'],filters=[('tic','in',ids)],use_threads=False).to_pylist())
    cat=H/'data/index/events.parquet'
    tces=pq.read_table(cat,columns=['tceid','tic','period','period_err','table'],filters=[('tic','in',ids)],use_threads=False).to_pylist()
    file=H/'results/known.csv'
    known=pd.read_csv(file,usecols=['tic','pl_name','status','pl_orbper','pl_rade'])
    known=known[known.tic.isin(ids)]
    write(X/'prior.csv',known.to_dict('records'));write(X/'local.csv',local);write(X/'sectors.csv.gz',rows);write(X/'public_tces.csv',tces)
    merged=[]
    for t in q:
        i=int(t['tic']);who=next((z for z in local if int(z['tic'])==i),{})
        s=sorted(set(r['sector']for r in rows if r['tic']==i))
        if len(s)!=int(float(t['n'])):print('static count differs',i,len(s),t['n'])
        p=known[(known.tic==i)&(known.pl_orbper>0)]
        m1,r,T=[num(t[k])for k in ('mass','rad','teff')]
        periods=hz(r,m1,T)if m1>0 and T>=2600 else [np.nan]*4
        merged.append(dict(tic=i,hostname=t['hostname'],ra=t['ra'],dec=t['dec'],sy_pmra=who.get('pmra',0.),sy_pmdec=who.get('pmdec',0.),hd_name='',hip_name='',gaia_dr3_id=who.get('source_id',''),n=len(s),
          sy_tmag=t['tmag'],st_teff=T,st_mass=m1,st_rad=r,pin=periods[0],prg=periods[1],pmg=periods[2],pout=periods[3],periods=' '.join(map(str,sorted(set(p.pl_orbper)))),ruwe=who.get('ruwe',''),ipd=who.get('ipd_frac_multi_peak',''),local=bool(who),ntce=who.get('ntce',''),sectors=' '.join(map(str,s)),has_transit=num(t['ntr'])>0,psnknown=t['psnknown'],rmin=t['rmin']))
    write(X/'hosts.csv',merged)
    jwrite(X/'source.json',dict(utc=now(),inventory=dig(u),prior=dig(file),gcns=dig(m),tce=dig(cat),identifiers=dig(Path('innerhosts/inputs.csv')),starting=len(allhosts),selected=len(selected),clear=len(q)))
    print(len(allhosts),len(selected),'direct clear',len(q),'n GCNS',len(local),'n TCE',len(tces))
def static():
    if (X/'allocation.json').exists():raise ValueError('sealed')
    ids=[int(q['tic'])for q in read(X/'hosts.csv')if num(q['psnknown'])>0.]
    cols='pl_name,hostname,hd_name,hip_name,tic_id,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_tmag,st_teff,st_rad,st_mass,st_lum,st_rotp,st_age,pl_orbper,pl_orbpererr1,pl_orbsmax,pl_orbeccen,pl_orbeccenerr1,pl_rade,pl_bmasse,pl_bmassprov,sy_pnum,discoverymethod,rv_flag,tran_flag,ttv_flag,pl_refname'
    base='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    condition=','.join("'TIC %d'"%i for i in ids)
    for k in ['ps','pscomppars']:
        f=X/(k+'.json')
        if f.exists():continue
        use=cols if k=='ps'else cols.replace('gaia_dr3_id,','').replace(',pl_refname','')
        query='SELECT '+use+' FROM '+k+' WHERE '+('default_flag=1 AND 'if k=='ps'else'')+'tic_id IN ('+condition+')'
        d,b=get(base,dict(query=query,format='csv'),50)
        if d.get('status')==200 and b.startswith(b'pl_name,hostname'):
            r=X/(k+'.csv.gz');r.write_bytes(gzip.compress(b,mtime=0));d['static']=dig(r)
        print(k,len(ids),d.get('status'),len(b),b[:120],flush=True)
        jwrite(f,d);time.sleep(1.3)
if __name__=='__main__':prepare();static()
