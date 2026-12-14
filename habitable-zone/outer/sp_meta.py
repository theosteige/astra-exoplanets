"""Static SPIRou directions and aggregate counts only. No individual epochs or velocities."""
from co_geometry import *
SP=Path('spirou')
INF=Path('../rv_infrared');R=INF/'reports'
CADC='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync'
PUB="o.collection = 'CFHT' AND o.instrument_name = 'SPIRou' AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13'"
FROM=" FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID = p.obsID "
def protect():
    if (SP/'time_lock.json').exists():raise FileExistsError
    SP.mkdir(exist_ok=True)
def idstring(s):return norm(s).replace('GLIESE','GJ').replace('GL','GJ')
def cached():
    protect()
    field=read(R/'prong2_spirou_mdwarf_metadata_pool.csv')
    group=read(R/'cadc_spirou_all_public_targets.csv')
    write(SP/'prior_positions.csv',[{k:x[k]for k in 'target_name n_obs span_d ra_deg dec_deg mass radius teff carmenes_id n_carm_rv n_nea nea_planets'.split()}for x in field])
    write(SP/'groups.csv',[{k:x[k]for k in ('target_name','n_obs','span_d')}for x in group])
    old=read(R/'master_blind_summary.csv')
    hard=set(x['spirou_target']for x in old if x['spirou_target'])|{x['target_name']for x in raw(INF/'locks/prong2b_spirou_temporal_lock.json')['targets']}
    # Also reserve every target in the previous 13-name time metadata screen.
    hard.update('Gl169.1A PM_J08402+3127 Gl300 GJ1105 GJ1012 GJ1256 PM_J21463+3813 Gl102 Gl905 GJ4063 Gl725B Gl480 GJ1289'.split())
    for pp in (R/'carmenes_controls_and_leads_spirou_meta.csv',):
        if pp.exists():
            for r in read(pp):hard.update(v.strip()for v in r.get('spirou_name','').split(',')if v.strip()and v.strip()!='ERR')
    jwrite(SP/'history.json',dict(sources={p.name:dig(p)for p in [R/'prong2_spirou_mdwarf_metadata_pool.csv',R/'cadc_spirou_all_public_targets.csv',R/'master_blind_summary.csv',R/'carmenes_controls_and_leads_spirou_meta.csv',INF/'locks/prong2b_spirou_temporal_lock.json']},names=sorted(hard)))
    print(len(hard),'previously screened names',sorted(hard))
def extra():
    protect()
    prior={r['target_name']for r in read(SP/'prior_positions.csv')}
    den={idstring(n)for n in raw(SP/'history.json')['names']}
    todo=[r for r in read(SP/'groups.csv')if r['target_name']not in prior and idstring(r['target_name'])not in den and int(r['n_obs'])>=90 and num(r['span_d'])>250 and re.match(r'^(?:G[JL]|PM|L(H?S)?[0-9]|ROSS|T[OI]|K2|Wolf|LP|BD|LTT|HIP|BARNARD|2MASS|HD |55CncB)',r['target_name'],re.I)]
    print(len(todo),[r['target_name']for r in todo],flush=True)
    for i in range(0,len(todo),15):
        part=todo[i:i+15];f=SP/('pos%02d.csv'%i)
        if f.with_suffix('.json').exists():
            if f.is_file():continue
            break
        names=','.join("'"+x['target_name'].replace("'","''")+"'"for x in part)
        q="SELECT o.target_name, AVG(COORD1(CENTROID(p.position_bounds))) AS ra_deg, AVG(COORD2(CENTROID(p.position_bounds))) AS dec_deg, COUNT(DISTINCT o.obsID) AS n_obs_chk"+FROM+"WHERE "+PUB+" AND o.target_name IN ("+names+") GROUP BY o.target_name"
        meta,b=get(CADC,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),55)
        if meta.get('status')!=200:
            jwrite(f.with_suffix('.json'),meta);print(meta.get('status'));break
        a=[{k.lower():s for k,s in r.items()}for r in csv.DictReader(io.StringIO(b.decode('utf-8-sig')))]
        if {r['target_name']for r in a}!={r['target_name']for r in part}:raise ValueError('identity or count')
        z=[]
        for r in part:
            v,=[x for x in a if x['target_name']==r['target_name']]
            if int(v['n_obs_chk'])!=int(r['n_obs']):print('mismatch excluded',r['target_name'],v['n_obs_chk'],r['n_obs']);continue
            z.append(dict(r,ra_deg=v['ra_deg'],dec_deg=v['dec_deg']))
        write(f,z);jwrite(f.with_suffix('.json'),dict(meta,output=dig(f)));print(i,len(z),flush=True)
        time.sleep(1.4)
if __name__=='__main__':cached();extra()
