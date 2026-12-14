"""Static stellar inventory and reservation guards for the HD 166620 feasibility study."""
from nd_static import *
import sys,xm_guard,xm_history,yr_guard
M=Path('maunder');HD='HD 166620';CID=794;TIC=75946144;GAIA=4610177733290768896
def initial():
    if (M/'time_lock.json').exists()or (M/'stars.csv').exists():raise ValueError('sealed')
    M.mkdir(exist_ok=True)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    path=BASE/'catalog/neid_enriched_pool_ge15n.csv'
    keys='cluster_id best_name simbad_neid qobject object_hdr sciobj all_names ra_deg dec_deg n_exp_total n_exp_clean n_nights_clean n_hr_exp n_hr_nights n_he_exp n_he_nights n_hr_seasons hard_block_unspent_rv prior_exact_neid prior_non_neid_rv prior_transit_list is_hard_blocked nearest_block_arcsec nea_hostname'.split()
    v=pc.read_csv(path,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=keys,column_types={k:pa.string()for k in keys})).to_pylist()
    q,=[x for x in v if int(x['cluster_id'])==CID]
    assert q['best_name']==HD and q['hard_block_unspent_rv']=='outer_kpf_hosts'and not q['prior_exact_neid']
    proto=BASE/'protocol/protocol_and_split_lock.json'
    if dig(proto)!='bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6':raise ValueError('NEID')
    p=json.loads(proto.read_bytes());prior={int(r['cluster_id'])for k in ['targets','pre_rv_exclusions']for r in p[k]}
    assert CID not in prior
    r,=pq.read_table(H/'data/index/local.parquet',filters=[('tic','=',TIC),('source_id','=',GAIA)],columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak'.split(),use_threads=False).to_pylist()
    n,=[x for x in read('kpf/hosts.csv')if x['host']==HD]
    t,=read('kpf/aliases/k01_tic.csv')
    assert int(t['TIC'])==TIC and int(t['GAIA'])==GAIA and t['2MASS']==r['name_2mass']
    star=dict(hostname=HD,target_name=HD,hd_name=HD,hip_name='HIP 88972',aliases='166620|HD166620|HIP88972|HIP 88972|2MASS J18093745+3827288|Gaia DR2 4610177733290768896|Gaia DR3 4610177733290768896|TIC 75946144|Gl 706|GJ 706|HR 6806|HIC 88972',cluster=CID,ra=r['ra16'],dec=r['dec16'],sy_pmra=r['pmra'],sy_pmdec=r['pmdec'],st_mass=n['mass'],st_rad=n['radius'],st_teff=n['teff'],**r)
    hz0=hz(*map(float,[n['radius'],n['mass'],n['teff']]))
    star.update(pin=hz0[0],pgh=hz0[1],pmg=hz0[2],pout=hz0[3],K3=K(3.,np.sqrt(hz0[0]*hz0[3]),float(n['mass'])),K10=K(10.,np.sqrt(hz0[0]*hz0[3]),float(n['mass'])))
    dneid=angle(star,num(q['ra_deg']),num(q['dec_deg']),2016.)
    dtic=angle(star,num(t['RAJ2000']),num(t['DEJ2000']),2000.)
    if max(dtic,dneid)>1.0:raise ValueError('direction')
    write(M/'stars.csv',[star]);write(M/'guard_cluster.csv',[dict(dneid=dneid,dtic=dtic,**q)])
    print(HD,GAIA,np.round([dtic,dneid,*hz0,star['K3'],star['K10']],3))
def inventory():
    if (M/'time_lock.json').exists()or (M/'guard.csv').exists():raise ValueError('guard already created')
    previous=xm_guard.extras
    def additional():
        yield from previous()
        yield from yr_guard.latest()
        for name,f,cols in [
            ('K2-left','../k2/tmp/left/directions.csv','tid Gaia ra16 dec16 pmra pmdec'),
            ('K2-left19','../k2/design/left19/sample.csv','tid Gaia ra16 dec16 pmra pmdec'),
            ('K2-knear','../k2/tmp/knear/directions.csv','tid GAIA ra16 dec16 pmra pmdec'),
            ('K2-deep','../k2/tmp/deep/directions.csv','tid Gaia ra dec pmra pmdec'),
            ('Kepler-wide','../ttv/wide/identity.csv','TIC GaiaDR3 ra16 dec16 pmra pmdec'),
            ('Kepler-binary','../ttv/binary/pairs.csv','KIC ra dec'),
            ('Kepler-binary-ids','../ttv/binary/identity.csv','KIC TIC GaiaDR3 ra16 dec16 pmra pmdec'),
            ('Kepler-binary-field','../ttv/binary/field_guard.csv','KIC GaiaDR3 ra16 dec16 pmra pmdec'),
            ('YR-10','yields/stars.csv','tic source_id ra16 dec16 pmra pmdec'),
            ('ND-4','neid4/stars.csv','tic source_id ra16 dec16 pmra pmdec')]:
            yield name,xm_guard.fieldlist(Path(f),cols.split())
    xm_guard.XM=M;xm_guard.extras=additional
    xm_guard.EPOCHS=xm_history.EPOCHS=sorted(set([1991.25,2027.,*xm_guard.EPOCHS]))
    xm_guard.verify()
    xm_history.XM=M;xm_history.CHOSEN=[HD]
    existing=xm_history.refs
    def safe_refs():
        for tag,p in existing():
            if tag.startswith('rv_neid-'):continue
            yield tag,p
    xm_history.refs=safe_refs;xm_history.main()
if __name__=='__main__':
    if sys.argv[1]=='star':initial()
    elif sys.argv[1]=='audit':inventory()
    else:raise ValueError('mode')
