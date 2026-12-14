"""Guard by identity, sky position and prior instrument usage. Does not read velocity columns."""
from nv_viz import *
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
def norm(x):return re.sub(r'[^A-Z0-9]','',str(x).upper())
def ident(s):
    u=norm(s)
    return u if len(u)>3 and u not in ('NONE','NONE0','UNDEFINED','NULL','UNKNOWN')else ''
def vec(ra,dec):
    a,b=np.radians([ra,dec]);return np.array((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b))).T
def keynames(r):
    fields='hostname tic_id gaia_dr3_id hip_name hd_name Target SName name star key main_id eso_target target_name SimbadName harps_main_id star_id dace_target target_catname Simbad TKS Name harps_name cls_name'.split()
    out={ident(r.get(k,''))for k in fields}
    for k,pfx in [('tic','TIC'),('prior_tic','TIC'),('tid','TIC'),('TOI','TOI'),('gaia_source_id','GAIADR3'),('Gaia','GAIADR3')]:
        if k not in r:continue
        val=str(r[k]).strip().replace('.0','')
        if val.isdigit()and int(val)>0:out.add(pfx+val)
        elif norm(val).startswith(pfx):out.add(norm(val))
    return out-{''}
def locate(r):
    for ra,de in [('ra_deg','dec_deg'),('ra','dec'),('_RA','_DE'),('RAJ2000','DEJ2000')]:
        a,b=num(r.get(ra)),num(r.get(de))
        if np.isfinite(a+b)and 0<=a<360 and abs(b)<=90:return vec(a,b)
def roster():
    rows=[]
    def add(src,usage,instrument,p,cols='',group=None,conditional=None):
        p=Path(p)
        if cols:
            # Static identifier columns in previously used bank files only.
            data=pq.read_table(p,columns=cols.split()).to_pylist()
        elif group:
            d=json.loads(p.read_bytes());data=d[group]
        else:data=read(p)
        if conditional:data=[q for q in data if conditional(q)]
        lookup={}
        for q in data:
            names=keynames(q)
            y=locate(q)
            unique=tuple(sorted(names)),tuple(y)if y is not None else None
            if unique in lookup or not names and y is None:continue
            lookup[unique]=dict(names=sorted(names),xyz=list(y)if y is not None else None)
        alias=str(p).replace(str(H),'$HIST')
        # Do not hash bank files by reading velocity values. Log the selected column projection.
        items=list(lookup.values());summary=sha(json.dumps(items,sort_keys=True).encode())
        rows.append((dict(source=src,usage=usage,instrument=instrument,path=alias,fields=cols or 'identity and sky position',rows=len(data),stars=len(items),projection_sha256=summary),items))
    add('history557','search','HARPS CLS',H/'results/rv_targets.csv')
    add('historybank','search','HARPS',H/'results/rv_search/bank_map.csv')
    add('historyMETA','bank','HARPS CLS',H/'data/rv/stars.parquet','name ra dec survey')
    add('historyH','bank','HARPS',H/'data/rv/rvbank2/table1.parquet','Target RAJ2000 DEJ2000')
    add('historyT16','bank','HIRES APF',H/'data/rv/tks16.parquet','Name')
    add('historyT20','bank','HIRES APF',H/'data/rv/tks20_s.parquet','TOI TKS _RA _DE')
    add('historyT24','bank','HIRES APF',H/'data/rv/tks24.parquet','TOI TKS')
    add('neonDR1','bank','CARMENES','../rv_neon/data/carmenes_catalog_hz.parquet','carmenes_id name ra dec prior_tic')
    add('neonC','search','CARMENES','../rv_neon/reports/carmenes_hz_candidates_all.csv')
    add('neonH','search','HARPS ESPRESSO','../rv_neon/reports/prong2_harps_hz_peaks.csv')
    add('coordA','search','HARPS ESPRESSO','../rv_coord/reports/prongA_discovery_peaks.csv')
    add('coordC1','search','CARMENES','../rv_coord/reports/prongC1_carmenes_gp_peaks.csv')
    for path in sorted(Path('../rv_coord/locks').glob('*.json')):
        name=path.name.split('_')[0][5:]
        inst=dict(A='HARPS ESPRESSO',B='ESPRESSO',C2='HARPS-N',D='HARPS-N',E='ESPRESSO',F='HIRES',G='HARPS')[name]
        add('coord'+name+'L','lock',inst,path,group='stars')
    add('coordHades','inventory','HARPS-N','../rv_coord/data/hades_stellar_params.parquet','Target SName ra dec')
    add('coordT','inventory','HIRES','../rv_coord/data/talor19_hires_stars_meta.parquet','Name ra dec')
    add('coordN','inventory','HARPS-N','../rv_coord/reports/dace_harpn_inventory.csv')
    add('infraN','lock','SPIROU','../rv_infrared/locks/prong2b_spirou_temporal_lock.json',group='targets')
    add('infraI','inventory','SPIROU','../rv_infrared/reports/prong2_spirou_mdwarf_metadata_pool.csv')
    add('south','lock','HARPS NIRPS','../rv_south/protocol/protocol_and_split_lock.json',group='targets')
    add('southI','inventory','HARPS NIRPS','../rv_south/catalog/eso_p3_mdwarf_sample.csv')
    for path in sorted(Path('cheops/rv').glob('*.csv')):
        add('outerCH','search','HARPS ESPRESSO HIRES',path)
    for prefix in ['','external/','blocked/','latek/','nearby/','precision/']:
        path=Path('../k2/design')/prefix/'sample.csv'
        if path.is_file():add('k2'+prefix.strip('/'),'k2','K2',path)
    return rows
def run():
    stars={x['hostname']:x for x in read(D/'hosts.csv.gz')}
    references=read(D/'rv_refs.csv.gz')
    for r in references:stars.setdefault(r['hostname'],r)
    tabs=roster();write(D/'guard_sources.csv',[x for x,_ in tabs])
    out=[];hits=defaultdict(list);allnames=defaultdict(set)
    for r in [*read(D/'hosts.csv.gz'),*references]:allnames[r['hostname']].update(keynames(r))
    for source,tab in tabs:
        xy=[np.array(z['xyz'])for z in tab if z['xyz']is not None]
        pos=[i for i,z in enumerate(tab)if z['xyz']is not None]
        tree=cKDTree(xy)if xy else None
        lookup=defaultdict(set)
        for j,z in enumerate(tab):
            for name in z['names']:lookup[name].add(j)
        for k,star in stars.items():
            matches=set()
            for a in allnames[k]:matches.update(lookup[a])
            v=locate(star)
            if tree is not None and v is not None:matches.update(pos[i]for i in tree.query_ball_point(v,r=300./206265.))
            for j in sorted(matches):
                y=tab[j]['xyz'];sep=np.linalg.norm(v-y)*206265. if y is not None and v is not None else None
                exact=sorted(set(tab[j]['names'])&allnames[k])
                flag=source['usage']if exact or sep is not None and sep<=300. else 'inspect'
                r=dict(host=k,tic=star['tic_id'],source=source['source'],usage=flag,instrument=source['instrument'],names=' '.join(tab[j]['names']),sep=round(sep,2)if sep is not None else '',match=' '.join(exact))
                out.append(r);hits[k].append(r)
    write(D/'guard.csv',out)
    shortlisted=sorted({r['hostname']for r in references if 0<num(r['pl_bmasse'])<=15 and 0<num(r['pl_rvamp'])and num(r['pl_rvamperr1'])<=1.25})
    priority=[]
    for k in shortlisted:
        s=stars[k]
        r={f:s[f]for f in ['hostname','tic_id','gaia_dr3_id','ra','dec','sy_pmra','sy_pmdec','st_mass','st_rad','st_teff','st_rotp','sy_tmag']}
        def matches(tags):return ' '.join(sorted({x['source']for x in hits[k]if x['usage']in tags}))
        r.update(search=matches(('lock','search')),bank=matches(('bank',)),inventory=matches(('inventory',)),k2=matches(('k2',)))
        priority.append(r)
    write(D/'guard_priority.csv',priority)
    print('hosts',len(stars),'short',len(priority),'no searched or reserved',sum(not (q['search']or q['k2'])for q in priority),
          'fully clean',sum(not(q['search']or q['bank']or q['k2'])for q in priority))
    print([q['hostname']for q in priority if not(q['search']or q['bank']or q['k2'])])
if __name__=='__main__':run()
