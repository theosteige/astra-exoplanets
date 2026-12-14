"""ν² Lupi date-only inventory. No velocities, errors or per-exposure measurement fields."""
from hw_inventory import *
from hw_eso import where
import pyarrow as pa,pyarrow.parquet as pq,sys
from pathlib import Path
LOCK=HW/'time_lock.json';DATES=HW/'dates';HOST='HD 136352'
ENDPOINT='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
ESO='https://archive.eso.org/tap_obs/sync'
LIMIT=5000
GUARDS={
 'rv_neid/protocol/protocol_and_split_lock.json':'bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6',
 'rv_south/protocol/protocol_and_split_lock.json':'8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e',
 'rv_coord/locks/prongA_pool_lock.json':'3230f982d14dd267688c797e6d8d791ce35f1c18a583a865706ba42f8edc24e7',
 'rv_coord/locks/prongB_temporal_lock.json':'c2c8cc40fef44424635610692343a878c2c00d3815e4bb0691b098cf7da5c083',
 'rv_coord/locks/prongC2_harpn_temporal_lock.json':'bc87c99842441b0c75b8bf83264cd8710562bec66b937241808091db9a95d328',
 'rv_coord/locks/prongD_hades_lock.json':'69d9caace1c7cc079e2318c4271562250e621551ce9d4ce2eddf6a2eea970999',
 'rv_coord/locks/prongE_espresso_ext_lock.json':'212577c97659ea4e04bf00b2f2570b01f5212464670670c1dd0848be3027baab',
 'rv_coord/locks/prongF_cls_northern_lock.json':'47669a526b5ff0ab60f42ffdbc4b06a1a0f57e295ba6ed49c4bfa35b9d981749',
 'rv_coord/locks/prongG_harps_temporal_lock.json':'0ad18ea33d61310640a18cbbcb8cbe13d377feb23a4b102bce6a147d2d6ad924'}
def selectors():
    q=[]
    def prior(k,f,fields,n,ms):q.append(dict(id=k,path=f,columns=fields.split(),n=n,filters=ms))
    prior('cls','legacy/data/rv/cls6.parquet','CPS Inst ObID BJD recno',47,{'CPS':['136352']})
    prior('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD',677,{'Target':['HD136352']})
    prior('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid mjd_obs drs_bjd tel_targ_alpha tel_targ_delta',685,{'main_id_simbad':['* nu.02 Lup','Gaia DR3 5902750202625226368']})
    cols='target_name s_ra s_dec t_min t_exptime obs_publisher_did'
    prior('p3har','rv_coord/data/eso_p3_harps_post2017_meta.parquet',cols,150,{'target_name':['HD136352']})
    prior('p3es','rv_coord/data/eso_p3_espresso_meta.parquet',cols,2,{'target_name':['HD136352']})
    prior('dace','rv_coord/data/dace_espresso_all_meta.parquet','target_name instrument_name spectrum_id target_catname obs_start_mjd ra_deg dec_deg',217,{'target_catname':['HD136352'],'target_name':['* nu.02 Lup']})
    cols='HD recno BJD Inst BibCode'.split()
    q.append(dict(id='spores',url=ENDPOINT,parameters={'-source':BASE+'table5','HD':'136352','-out':','.join(cols),'-out.max':LIMIT,'-out.form':'TSV'},n=0,minimum=463,max_exclusive=LIMIT,columns=cols))
    cols='obs_publisher_did dp_id obs_creator_did obs_id target_name instrument_name obs_collection s_ra s_dec t_min t_max t_exptime obs_release_date'.split()
    query='SELECT '+','.join(cols)+' FROM ivoa.ObsCore WHERE '+where()+" AND target_name='HD136352'"
    q.append(dict(id='eso',url=ESO,parameters=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query,MAXREC='1054'),n=1053,columns=cols))
    return dict(host=HOST,tic='136916387',gaia='5902750168276592256',guard=GUARDS,projections=q)
def verify(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('lock')
    m=json.loads(LOCK.read_bytes())
    for k,h in m['files'].items():
        f=Path(k)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('dependency '+k)
    if m['selectors']!=selectors():raise ValueError('scope')
    q=m['selectors']['projections']
    print('PASS',len(m['files']),len(q),sum(v['n']for v in q),q[-2]['columns'])
    return m
def local(a):
    root=H if a['path'].startswith('legacy/')else Path('..')
    f=root/a['path'].removeprefix('legacy/')
    if f.is_symlink()or not f.resolve().is_relative_to(root.resolve()):raise ValueError('scope')
    match=a['filters'];filters=[(k,'in',vals)for k,vals in match.items()]
    rows=pq.read_table(f,columns=a['columns'],filters=filters,use_threads=False).to_pylist()
    if any(x[k]not in vals for x in rows for k,vals in match.items()):raise ValueError('ID')
    return rows,{}
def remote(a):
    key=a['id'];params=a['parameters'];fields=a['columns']
    resp=requests.get(a['url'],params=params,timeout=(35,130),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    if resp.status_code!=200:raise RuntimeError('status '+str(resp.status_code))
    b=resp.content;txt=b.decode('utf-8-sig')
    if key=='spores':
        ls=[x for x in txt.splitlines()if x and not x.startswith('#')]
        if not ls or ls[0].split('\t')!=fields:raise ValueError('TSV fields '+str(ls and ls[0].split('\t')))
        start=next(i for i in [1,2]if set(''.join(ls[i].split('\t')))<={'-'})
        cells=[s.split('\t')for s in ls[start+1:]]
        if any(len(s)!=len(fields)for s in cells)or not a['minimum']<=len(cells)<a['max_exclusive']:raise ValueError('table count or shape '+str(len(cells)))
        out=[{k:t.strip()for k,t in zip(fields,row)}for row in cells]
        if {r['HD']for r in out}!={'136352'}or len({r['recno']for r in out})!=len(out):raise ValueError('target or ID')
        if not all(2446000<float(r['BJD'])<2461000 for r in out):raise ValueError('BJD')
    elif key=='eso':
        t=csv.DictReader(io.StringIO(txt))
        if [z.lower()for z in t.fieldnames]!=fields:raise ValueError('ESO fields')
        out=[{k.lower():v for k,v in row.items()}for row in t];expected={x['instrument_name']:int(x['n'])for x in read(HW/'eso_counts.csv')}
        if Counter(r['instrument_name']for r in out)!=expected or {r['target_name']for r in out}!={'HD136352'}:raise ValueError('ESO target')
        if any(not x['obs_release_date']or x['obs_release_date'][:10]>'2026-12-13'for x in out):raise ValueError('release')
    else:raise ValueError('scope')
    return out,dict(url=resp.url,status=resp.status_code,source_sha256=sha(b),bytes=len(b))
def run(code):
    m=verify(code)
    if not H or any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('previous locks')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);DATES.mkdir(exist_ok=True)
    for a in m['selectors']['projections']:
        key=a['id'];f=DATES/(key+'.csv.gz');r=DATES/(key+'.json');err=DATES/(key+'_error.json')
        if err.exists():raise ValueError('failed request')
        if r.exists():
            tr=json.loads(r.read_bytes())
            if tr['registration']!=code or tr['projected']!=dig(f):raise ValueError('old')
            continue
        if f.exists():raise ValueError('exists')
        try:
            entries,meta=local(a)if 'path'in a else remote(a)
            if a['n']and len(entries)!=a['n']:raise ValueError('count '+str(len(entries)))
            if any(list(x)!=a['columns']for x in entries):raise ValueError('unexpected columns')
        except Exception as e:
            desc=str(e)[:160]if isinstance(e,(ValueError,RuntimeError))else type(e).__name__
            jwrite(err,dict(utc=now(),registration=code,key=key,error=desc))
            raise
        write(f,entries);jwrite(r,dict(utc=now(),registration=code,projected=dig(f),key=key,rows=len(entries),**meta))
        print('DATE ONLY',key,len(entries),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':run(sys.argv[2])
    else:raise ValueError('mode')
