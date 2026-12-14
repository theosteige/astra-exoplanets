"""YR schedule projection. Fixed catalog, public date and prior ID selectors only."""
from yr_counts import *
from yr_eso import SAFE
from nv_meta import BASE as VIZE
from co_query import TAP
import sj_dates as sj
import sys,pyarrow as pa,pyarrow.csv as pacsv,pyarrow.parquet as pq
TL=YR/'time_lock.json';DAT=YR/'dates'
CAR={'GJ 625':'J16254+543','Wolf 359':'J10564+070','HD 147379':'J16167+672S','LTT 3780':'J10185-117','TOI-1685':'J04343+430','TOI-1468':'J01066+192'}
PUB=[
 ('lofar','GJ 625','J/A+A/706/A98/tablea1',291,0),
 ('wolf6','Wolf 359','J/AJ/166/260/table6',275,2400000),
 ('wolf7','Wolf 359','J/AJ/166/260/table7',12,0),
 ('wolf8','Wolf 359','J/AJ/166/260/table8',68,0),
 ('hd','HD 147379','J/A+A/678/A90/hd147379',146,2400000),
 ('ltt','LTT 3780','J/other/Sci/377.1211/ltt3780r',124,0),
 ('ltt2','LTT 3780','J/AJ/160/3/table2',63,2457000),
 ('t1685','TOI-1685','J/other/Sci/377.1211/toi1685r',91,0),
 ('t1468c','TOI-1468','J/A+A/666/A155/tableb2',65,0),
 ('t1468m','TOI-1468','J/A+A/666/A155/tableb3',32,0),
 ('t521','TOI-521','J/A+A/705/A260/toi521e',21,0)]
COLS='obs_publisher_did,dp_id,obs_creator_did,obs_id,target_name,instrument_name,obs_collection,s_ra,s_dec,t_min,t_max,t_exptime,calib_level,obs_release_date,dataproduct_subtype,em_min,em_max,em_xel,em_res_power'
PROT={'neid':'bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6','south':'8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e'}
def selectors():
    desc={q['path']:q for q in map(json.loads,(YR/'schema.jsonl').read_text().splitlines())}
    count={q['path']:int(q['n'])for q in read(YR/'catalogs.csv')}
    public=[];previous=[]
    for key,star,tab,n,offset in PUB:
        cols=[f['field']for f in desc[tab]['fields']if f['field']in ('recno','BJD','Arm','Inst')]
        if n!=count[tab]or cols not in [['recno','BJD','Inst'],['recno','BJD','Arm'],['recno','Arm','BJD'],['recno','BJD']]:raise ValueError('metadata census')
        params={'-source':tab,'-out':','.join(cols),'-out.max':str(n+1)}
        public.append(dict(id=key,host=star,count=n,offset=offset,base=VIZE,params=params,fields=cols))
    def tap(key,star,label,n,service,sql,cols):
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=str(n+1))
        public.append(dict(id=key,host=star,label=label,count=n,base=service,params=params,fields=cols))
    tap('gl406','Wolf 359','Gl406',695,sj.CADC,'SELECT '+sj.FIELDS+sj.BASE+"o.target_name = 'Gl406' ORDER BY p.time_bounds_lower ASC",sj.EXPECT)
    for key,star,label,n in [('nr406','Wolf 359','GJ406',131),('nr732','LTT 3780','TOI-732',37)]:
        if [int(r['n'])for r in read(YR/'eligible_eso.csv')if r['target_name']==label]!=[n]:raise ValueError('ESO count')
        tap(key,star,label,n,TAP,'SELECT '+COLS+' FROM ivoa.ObsCore WHERE '+SAFE+" AND target_name='"+label+"' ORDER BY t_min,dp_id",COLS.split(','))
    def add(key,path,cols,n,match=None):
        previous.append(dict(id=key,path=path,fields=cols.split(),count=n,match=match or {}))
    add('dr1','rv_neon/data/carmenes_rvs.parquet','object bjd',477,{'object':list(CAR.values())})
    add('cab','rv_neon/data/cab_vet/J16167+672S.parquet','BJD',191)
    add('hades','rv_coord/data/hades_bjd_meta_only.parquet','Target BJD',164,{'Target':['GJ625']})
    for key,src in [('had1','prongD_hades_ep1_only/GJ625_hades_ep1.csv'),('had2','holdout_prongD_hades_ep2/GJ625_hades_ep2.csv')]:
        add(key,'rv_coord/data/'+src,'bjd',78)
    add('cls','legacy/data/rv/cls6.parquet','CPS Inst ObID BJD recno',182,{'CPS':['gl625','147379a','147379b']})
    add('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid drs_bjd mjd_obs',79,{'main_id_simbad':['Wolf  359']})
    add('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno BJD',79,{'Target':['GJ406']})
    cols='target_name s_ra s_dec t_min t_exptime obs_publisher_did'
    add('p3har','rv_coord/data/eso_p3_harps_post2017_meta.parquet',cols,104,{'target_name':['GJ406','Gl406','Wolf359','TOI-732']})
    add('p3es','rv_coord/data/eso_p3_espresso_meta.parquet',cols,28,{'target_name':['G 162-44','TOI-1468','TOI-521']})
    add('dace','rv_coord/data/dace_espresso_all_meta.parquet','spectrum_id target_name obs_start_mjd ra_deg dec_deg',6,{'target_name':['G 162-44','LSPM J0106+1913']})
    for tag,n in [('J01048-181',20),('J14342-125',18),('J16554-083N',47)]:
        add(tag,'rv_neon/data/holdout_nirps/'+tag+'_nirps.csv','dp_id bjd',n)
    add('clusters','rv_neid/catalog/neidl2_cluster_map.parquet','cntr cluster_id',28,{'cluster_id':[723,48]})
    add('neid','rv_neid/catalog/neidl2_public_sci_meta.parquet','cntr expid l2filename obsmjd exptime qrad qdecd',28,{'cntr':'clusters.cntr'})
    add('south','rv_south/protocol/protocol_and_split_lock.json','dp_id night t_min',2418,{'ep1_dp_ids':['NIRPS'],'ep2_dp_ids':['NIRPS']})
    return dict(public=public,previous=previous,protocol=PROT)
def verify(code):
    if TL.is_symlink() or dig(TL)!=code:raise ValueError('registration')
    m=json.loads(TL.read_bytes())
    for key,h in m['files'].items():
        p=Path(key)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('frozen input '+key)
    if m['selectors']!=selectors():raise ValueError('selectors')
    return m
def validate_prior(denied,rows,k):
    if k=='clusters':
        if len(set(x['cntr']for x in rows))!=28 or Counter(x['cluster_id']for x in rows)!={723:12,48:16}:raise ValueError('cluster counts')
    for field,source in [('cntr','cntr_ids'),('l2filename','l2filenames'),('cluster_id',None)]:
        if field not in rows[0]:continue
        forbidden={str(s[field])for s in denied}if not source else {str(v)for s in denied for tag in ('ep1','ep2')for v in s[tag+'_'+source]}
        if forbidden & {str(x[field])for x in rows}:raise ValueError('NEID overlap')
def previous(m,code):
    pa.set_cpu_count(1);pa.set_io_thread_count(1);DAT.mkdir(exist_ok=True)
    p=Path('../rv_neid/protocol/protocol_and_split_lock.json')
    if dig(p)!=PROT['neid']:raise ValueError('NEID scope')
    prior=json.loads(p.read_bytes())['targets']
    for q in m['selectors']['previous']:
        key=q['id'];f=DAT/(key+'.csv.gz');g=DAT/(key+'.json')
        if g.exists():
            a=json.loads(g.read_bytes())
            if a['registration']!=code or a['sha256']!=dig(f):raise ValueError('old projection')
            continue
        if f.exists():raise ValueError('file collision')
        rel=q['path'];root=Path('..')
        if rel.startswith('legacy/'):
            if not H:raise RuntimeError('historical paths required')
            root=H;rel=rel.split('/',1)[1]
        p=root/rel;cols=q['fields'];match=q['match']
        if p.is_symlink()or not p.resolve().is_relative_to(root.resolve()):raise ValueError('scope')
        if key=='south':
            if dig(p)!=PROT['south']:raise ValueError('southern protocol')
            rows=[{k:obs[k]for k in cols}for star in json.loads(p.read_bytes())['targets']for arm in match for obs in star[arm].get('NIRPS',[])]
        elif p.suffix=='.csv':
            rows=pacsv.read_csv(p,read_options=pacsv.ReadOptions(use_threads=False),convert_options=pacsv.ConvertOptions(include_columns=cols,column_types={k:'string'for k in cols})).to_pylist()
        else:
            if key=='neid':match={'cntr':[int(x['cntr'])for x in read(DAT/'clusters.csv.gz')]}
            filters=[(k,'in',v)for k,v in match.items()]or None
            rows=pq.read_table(p,columns=cols,filters=filters,use_threads=False).to_pylist()
            if any(x[k]not in v for x in rows for k,v in match.items()):raise ValueError('filter')
        if len(rows)!=q['count']or any(list(x)!=cols for x in rows):raise ValueError('local count '+key+' '+str(len(rows)))
        if key in ('clusters','neid'):validate_prior(prior,rows,key)
        write(f,rows);jwrite(g,dict(id=key,registration=code,utc=now(),count=len(rows),sha256=dig(f)))
        print(key,len(rows),flush=True)
def parse(q,b):
    cols=q['fields']
    if q['base']==VIZE:
        lines=[x for x in b.decode(errors='replace').splitlines()if x.strip()and not x.startswith('#')]
        if len(lines)<3 or lines[0].split('\t')!=cols:raise ValueError('journal projection')
        j=next((i for i,x in enumerate(lines)if re.fullmatch(r'[\s-]+',x)),None)
        if j is None:raise ValueError('journal separator')
        rows=[]
        for z in lines[j+1:]:
            a=z.split('\t')
            if len(a)!=len(cols):raise ValueError('journal width')
            r=dict(zip(cols,[v.strip()for v in a]))
            if not r['recno'].isdigit()or not 2440000<num(r['BJD'])+q['offset']<2462000:raise ValueError('time origin')
            if any(not re.fullmatch(r'[A-Za-z0-9 _+./()\-]{1,42}',r[k])for k in ('Arm','Inst')if k in r):raise ValueError('facility label')
            rows.append(r)
        if sorted(int(z['recno'])for z in rows)!=list(range(1,q['count']+1)):raise ValueError('journal count')
    else:
        rows=[{k.lower():v for k,v in row.items()}for row in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
        if not rows or any(list(row)!=cols for row in rows):raise ValueError('TAP schema')
        sp=q['base']==sj.CADC;field='uri'if sp else'dp_id'
        if len(rows)!=q['count']or len({x[field]for x in rows})!=len(rows):raise ValueError('TAP count')
        for z in rows:
            if z['target_name']!=q['label']:raise ValueError('TAP identity')
            if sp:
                if sj.product(z['uri'])+'v'!=z['product_id'] or not 57000<num(z['mjd_start'])<=num(z['mjd_end'])<61400:raise ValueError('CADC product')
                date=z['public_date']
            else:
                if z['instrument_name']!='NIRPS'or z['obs_collection']!='NIRPS'or 'TRUNCAT'in z['obs_creator_did'].upper()or not 59945<=num(z['t_min'])<60676:raise ValueError('ESO product')
                date=z['obs_release_date']
            if not date or date[:10]>'2026-12-13':raise ValueError('release')
    return rows
def remote(m,code):
    DAT.mkdir(exist_ok=True)
    for q in m['selectors']['public']:
        key=q['id'];f=DAT/(key+'.csv.gz');g=DAT/(key+'.json')
        if g.exists():
            a=json.loads(g.read_bytes())
            if a['registration']!=code or ('sha256'in a and a['sha256']!=dig(f)):raise ValueError('old projection')
            continue
        if f.exists():raise ValueError('file collision')
        d=dict(id=key,registration=code,attempts=[])
        for k in range(3):
            meta,b=get(q['base'],q['params'],70);d['attempts'].append(meta)
            if meta.get('status')==429:
                jwrite(g,dict(d,problem='429'));raise RuntimeError('cooldown')
            if meta.get('status')==200 and b.strip()and b.lstrip()[:1]!=b'<':break
            if k<2:time.sleep(6*(k+1))
        try:
            if meta.get('status')!=200:raise ValueError('service')
            rows=parse(q,b);write(f,rows);d.update(count=len(rows),sha256=dig(f))
            if q['base']==VIZE:d.update(labels=dict(Counter(z.get('Arm')or z.get('Inst')or 'single'for z in rows)))
        except ValueError as err:d['problem']=str(err)[:45]
        jwrite(g,d);print(key,d.get('count',0),d.get('labels'),d.get('problem',''),flush=True)
        time.sleep(1.6)
if __name__=='__main__':
    mode,code=sys.argv[1:];m=verify(code)
    print('PASS',len(m['files']),*[sum(x['count']for x in m['selectors'][k])for k in ['public','previous']],flush=True)
    if mode=='local':previous(m,code)
    elif mode=='public':remote(m,code)
    elif mode!='verify':raise ValueError('mode')
