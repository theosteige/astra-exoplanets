"""Four NEID clusters. Accepted identifiers, coordinates and dates only, with prior exposure guards."""
from nd_static import *
import sys
TL=ND/'time_lock.json';DAT=ND/'dates'
NEID='rv_neid/catalog/neidl2_public_sci_meta.parquet'
CAR={BA:'J17578+046',LA:'J11033+359',NE:'J15583+354',SF:'J06011+595'}
CLUSTER={BA:224,LA:254,NE:28,SF:38}
GUARD={
 'rv_neid/protocol/protocol_and_split_lock.json':'bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6',
 'rv_south/protocol/protocol_and_split_lock.json':'8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e',
 'rv_coord/locks/prongE_espresso_ext_lock.json':'212577c97659ea4e04bf00b2f2570b01f5212464670670c1dd0848be3027baab',
 'rv_coord/locks/prongF_cls_northern_lock.json':'47669a526b5ff0ab60f42ffdbc4b06a1a0f57e295ba6ed49c4bfa35b9d981749',
 'rv_coord/locks/prongG_harps_temporal_lock.json':'0ad18ea33d61310640a18cbbcb8cbe13d377feb23a4b102bce6a147d2d6ad924'}
def selectors():
    q=[]
    def add(key,path,cols,n,match=None):q.append(dict(id=key,path=path,fields=cols.split(),count=n,match=match or{}))
    add('clusters','rv_neid/catalog/neidl2_cluster_map.parquet','cntr cluster_id',544,{'cluster_id':[x[0]for x in LOOK.values()]})
    add('neid',NEID,'cntr expid l2filename l2procversion swversion obsmjd exptime obsmode object qobject sciobj simbadmainid qrad qdecd tcsrad tcsdecd',544,{'cntr':'clusters.cntr'})
    add('other',NEID,'cntr obsmjd l2filename',10278,{'cntr':'protocol.ep1_cntr_ids+ep2_cntr_ids'})
    add('south','rv_south/protocol/protocol_and_split_lock.json','arm inst dp_id t_min night',232,{'target_name':['GJ699']})
    add('dr1','rv_neon/data/carmenes_rvs.parquet','object bjd',1049,{'object':list(CAR.values())})
    add('cls','legacy/data/rv/cls6.parquet','CPS Inst ObID BJD recno',1054,{'CPS':['gl699','95735']})
    add('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid drs_bjd mjd_obs',335,{'main_id_simbad':["NAME Barnard's star"]})
    add('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD',335,{'Target':['GJ699']})
    cols='target_name s_ra s_dec t_min t_exptime obs_publisher_did'
    add('p3har','rv_coord/data/eso_p3_harps_post2017_meta.parquet',cols,304,{'target_name':['Barnards-star','GJ699','GJ699-HA','GJ699-HE','Gl699','NAME Barnards star']})
    add('p3es','rv_coord/data/eso_p3_espresso_meta.parquet',cols,242,{'target_name':['NAME Barnards star']})
    add('dace','rv_coord/data/dace_espresso_all_meta.parquet','spectrum_id target_name obs_start_mjd ra_deg dec_deg',158,{'target_name':["Barnard's star"]})
    add('e1','rv_coord/data/prongE_ep1_only/NAME_Barnards_star_esop3_ep1.csv','dp_id bjd',118)
    add('tal','rv_coord/data/holdout_prongC_hires/G192_13_talor19.csv','bjd',24)
    for k,n in [('Gl411',722),('GJ3378',427)]:add(k,'rv_infrared/data/prong1_spirou_headers/'+k+'_vfits_headers.csv','uri drsobjn bjd mjdmid exptime',n)
    return dict(projections=q,guard=GUARD)
def verify(code):
    if TL.is_symlink()or dig(TL)!=code:raise ValueError('registration')
    m=json.loads(TL.read_bytes())
    for key,h in m['files'].items():
        p=Path(key)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('frozen input '+key)
    if m['selectors']!=selectors():raise ValueError('scope')
    Q=m['selectors']['projections']
    print('PASS',len(m['files']),len(Q),sum(k['count']for k in Q))
    return m
def prior():
    for s,h in GUARD.items():
        f=Path('..')/s
        if f.is_symlink()or not f.resolve().is_relative_to(Path('..').resolve())or dig(f)!=h:raise ValueError('guard '+s)
    lock=json.loads((Path('..')/next(iter(GUARD))).read_bytes())
    denied=lock['targets'];cols=set()
    if set(int(x['cluster_id'])for x in denied+lock['pre_rv_exclusions'])&{v[0]for v in LOOK.values()}:raise ValueError('assignment')
    ids={int(v)for t in denied for arm in ['ep1','ep2']for v in t[arm+'_cntr_ids']}
    l2={str(v)for t in denied for arm in ['ep1','ep2']for v in t[arm+'_l2filenames']}
    if len(ids)!=len(l2)or len(ids)!=10278:raise ValueError('scope')
    return ids,l2
def extract(q,ids):
    key=q['id'];rel=q['path'];root=Path('..')
    if rel.startswith('legacy/'):
        if not H:raise ValueError('historical paths required')
        root=H;rel=rel.split('/',1)[1]
    p=root/rel;cols=q['fields'];match=q['match']
    if p.is_symlink()or not p.resolve().is_relative_to(root.resolve()):raise ValueError('input scope')
    if key=='south':
        targets=[s for s in json.loads(p.read_bytes())['targets']if s['target_name']in match['target_name']]
        if len(targets)!=1:raise ValueError('south scope')
        rows=[dict(arm=j,inst=k,**{c:obs[c]for c in cols[2:]})for j in ['ep1','ep2']for k in ['HARPS','NIRPS']for obs in targets[0][j+'_dp_ids'][k]]
        if Counter((t['arm'],t['inst'])for t in rows)!={('ep1','HARPS'):88,('ep2','HARPS'):5,('ep1','NIRPS'):90,('ep2','NIRPS'):49}:raise ValueError('south counts')
    elif p.suffix=='.csv':
        rows=pc.read_csv(p,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={k:'string'for k in cols})).to_pylist()
    elif p.suffix=='.parquet':
        if key=='neid':match={'cntr':[int(x['cntr'])for x in read(DAT/'clusters.csv.gz')]}
        if key=='other':match={'cntr':sorted(ids)}
        filters=[(k,'in',v)for k,v in match.items()]
        rows=pq.read_table(p,columns=cols,filters=filters,use_threads=False).to_pylist()
        if any(x[k]not in v for x in rows for k,v in match.items()):raise ValueError('filter')
    else:raise ValueError('format')
    if len(rows)!=q['count']or any(list(x)!=cols for x in rows):raise ValueError('count or columns '+key+' '+str(len(rows)))
    return rows
def run(m,code):
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    ids,l2=prior();DAT.mkdir(exist_ok=True)
    for q in m['selectors']['projections']:
        key=q['id'];f=DAT/(key+'.csv.gz');g=DAT/(key+'.json')
        if g.exists():
            a=json.loads(g.read_bytes())
            if a['registration']!=code or a['sha256']!=dig(f):raise ValueError('old projection')
            continue
        if f.exists():raise ValueError('file collision')
        rows=extract(q,ids)
        if key in ('clusters','neid','other'):
            ns={int(x['cntr'])for x in rows}
            if len(ns)!=len(rows)or (ns!=ids if key=='other'else bool(ns&ids)):raise ValueError('identifier collision')
            if key=='clusters':
                if Counter(int(r['cluster_id'])for r in rows)!={LOOK[t][0]:n for t,n in CLUSTER.items()}:raise ValueError('count by target')
            else:
                paths={x['l2filename']for x in rows}
                if len(paths)!=len(ns)or (paths!=l2 if key=='other'else bool(paths&l2)):raise ValueError('product collision')
        write(f,rows);jwrite(g,dict(id=key,registration=code,utc=now(),count=len(rows),sha256=dig(f)))
        print(key,len(rows),flush=True)
if __name__=='__main__':
    m=verify(sys.argv[2])
    if sys.argv[1]=='dates':run(m,sys.argv[2])
    elif sys.argv[1]!='verify':raise ValueError('mode')
