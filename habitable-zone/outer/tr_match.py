"""Match the 40 VizieR TRAPPIST-South catalogue positions to GCNS and known TICs."""
from gx_active import *
from gx_ground import GROUND
from sp_positions import move
R=Path('trappists')
def tr_safe():
    if (R/'time_lock.json').exists()or(R/'allocation.json').exists():raise FileExistsError('sealed')
    R.mkdir(exist_ok=True)
def names():
    tr_safe();t=GROUND/'stars_trappist.csv.gz';z=read(t)
    if dig(t)!=json.loads((GROUND/'stars_trappist.json').read_bytes())['output']or {r['Number']for r in z}!={str(i)for i in range(1,41)}:raise ValueError('roster')
    return z
def join():
    pa.set_cpu_count(1);pa.set_io_thread_count(1);a=names()
    f=H.parent/'data/derived/gcns.parquet';h=H/'data/index/local.parquet'
    col='source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak gcns_prob wd_prob name_2mass j_m_2mass k_m_2mass k_msig_2mass'.split()
    g=pq.read_table(f,columns=col,use_threads=False)
    ra,dec,u,v=[g[k].to_numpy().astype(float)for k in ('ra','dec','pmra','pmdec')]
    ix=np.flatnonzero(np.isfinite(ra+dec+u+v));p=move(ra[ix],dec[ix],u[ix],v[ix],2015.);tree=cKDTree(p)
    q=np.asarray([vec(num(r['RA_ICRS']),num(r['DE_ICRS']))for r in a]);sep,j=tree.query(q,k=2);sep*=206265.
    candidates=g.take(pa.array(ix[j[:,0]])).to_pylist()
    use=[r['source_id']for r,d in zip(candidates,sep)if d[0]<=10.]
    data=pq.read_table(h,columns=['tic','source_id','tmag','n'],use_threads=False,filters=[('source_id','in',use)])
    mapping=defaultdict(list)
    for x in data.to_pylist():mapping[x['source_id']].append(x)
    qspec=read(GROUND/'stars_sso.csv.gz');ss={t['2MASS'].replace(' ',''):t for t in qspec}
    arr=[]
    for i,(r,d,c)in enumerate(zip(a,sep,candidates)):
        valid=d[0]<=4. and d[1]>10.;tic=mapping[c['source_id']]if valid else[]
        r16=c['ra']if valid else num(r['RA_ICRS']);d16=c['dec']if valid else num(r['DE_ICRS'])
        nm=str(c['name_2mass']).replace(' ','')if valid else'';spec=ss.get(nm,{})
        tr=dict(number=r['Number'],name=r['Name'],source_id=c['source_id']if valid else'',ra16=r16,dec16=d16,pmra=c['pmra']if valid else 0.,pmdec=c['pmdec']if valid else 0.,tic=' '.join(str(x['tic'])for x in tic),n2m=max([0]+[x['n']for x in tic]),tmag=min([num(x['tmag'])for x in tic]or[np.nan]),name2=nm,kmag=r['Kmag'],Rlit=r['Rad'],Mlit=r['Mass'],d1=round(d[0],4),d2=round(d[1],3),valid=int(valid),parallax=c['parallax']if valid else'',g=c['phot_g_mean_mag']if valid else'',rp=c['phot_rp_mean_mag']if valid else'',ruwe=c['ruwe']if valid else'',ipd=c['ipd_frac_multi_peak']if valid else'',k_gcns=c['k_m_2mass']if valid else'')
        k=num(tr['k_gcns']);mk=k+5*np.log10(num(tr['parallax'])/100)if valid else np.nan
        s=read(SP/'sequence.csv');teff=np.interp(mk,[num(x['mk'])for x in s],[num(x['teff'])for x in s])if 4.<mk<10.5 else np.nan
        tr.update(mk=mk,mktemp=teff,spc=spec.get('SPC',''),temp=spec.get('Teff',''),binary=spec.get('KnownBin',''))
        arr.append(tr)
    write(R/'stars.csv',arr)
    jwrite(R/'stars.json',dict(utc=now(),gcns=dig(f),idx=dig(h),columns=col,survey=dig(GROUND/'stars_trappist.csv.gz'),sso=dig(GROUND/'stars_sso.csv.gz'),output=dig(R/'stars.csv')))
    print('matched',sum(x['valid']for x in arr),'speculoos',sum(bool(x['spc'])for x in arr),'2 min',sum(x['n2m']>0 for x in arr),flush=True)
    print('unmatched',[(x['name'],x['d1'])for x in arr if not x['valid']])
if __name__=='__main__':join()
