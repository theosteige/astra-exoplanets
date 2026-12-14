"""Only identity columns are read from search rosters. A roster match does not imply any data consumption."""
from dp_mask import *
from scipy.spatial import cKDTree
YEARS=[2000.,2016.,2020.,2024.,2028.]
def paths():
    base=Path('../astra-exoplanets/habitable-zone')
    for f,p in [('prior-TESS',H/'results/search_cohorts.csv'),('prior-RV',H/'results/rv_targets.csv'),('prior-hosts',H/'results/ps_compact.csv'),('survey','../survey/stars.csv'),('hybrid','../survey/hybrid/stars.csv.gz'),('revisit',base/'revisit/allocation.csv.gz'),('frontier',base/'frontier/stars.csv.gz'),('far1',base/'far/far1/stars.csv'),('ffi','../ffi/cohort.csv'),('ffi-actual','../ttv/ffi_footprint.csv'),('ffi2','../ffi2/roster.csv'),('ffi2-static','../ffi2/metadata/eligible.csv.gz'),('ridge','../ttv/ridge/roster.csv'),('ngts','../ttv/ngts/roster.csv'),('ngts-check','../ttv/ngts/mirror/all_guard.csv'),('earlier-hosts','target_list.csv'),('early-late','late/stars.csv'),('K2-hosts','kbridge/eligible.csv'),('MEarth','mearth/stars.csv.gz'),('GCNS-ultra','gaiaultra/directions.csv.gz'),('RV-summary',DP/'stars.csv'),('RV-own',DP/'our_stars.csv')]:
        yield f,Path(p)
    for extra in ('','external','blocked','latek','nearby'):
        yield 'K2-'+(extra or'primary'),Path('../k2/design')/extra/'sample.csv'
    for extra in ('neid4','gaps','harpn649','yields','novelrv','pairir','ohp','joint725','ropes','xm','xrayrv'):
        yield 'RV-'+extra,Path(extra)/'stars.csv'
    for extra,p in [('RV-infrared','../rv_infrared/reports/prong2_spirou_mdwarf_metadata_pool.csv'),('RV-VIS','../rv_coord/reports/hades_harpn_overlap.csv'),('RV-ESPRESSO','../rv_coord/reports/eso_p3_espresso_inventory.csv'),('RV-HN','../rv_coord/reports/dace_harpn_inventory.csv'),('RV-NEID','../rv_neid/catalog/neidl2_all_clusters.csv'),('RV-south-guard','nirps/scope.csv'),('RV-legacy','quiet/hosts.csv'),('RV-N','north/guard_priority.csv'),('RV-UV','uves/identities.csv'),('RV-C','coralie/stellar.csv'),('RV-KPF','kpf/hosts.csv'),('RV-HIRES','hires25/priority.csv'),('RV-APF','pfs/hosts.csv')]:
        yield extra,Path(p)
def choose(p):
    with (gzip.open if p.suffix=='.gz'else open)(p,'rt',encoding='utf-8-sig')as fh:k=next(csv.reader(fh))
    def first(keys):
        return next((z for z in keys.split()if z in k),'')
    return [first(keys)for keys in ['source_id gaia_dr3_id gid nearest gaia Gaia','tic tic2 tid tic_id','ra16 ra ra_deg','dec16 dec dec_deg','pmra sy_pmra','pmdec sy_pmdec','name_2mass tm_name tm','hostname host target_name name key best_name label link']]
def norm(x):
    v=x.split()[-1]if x.strip()else''
    if v.endswith('.0'):v=v[:-2]
    return v if v.isdigit()and int(v)>0 else''
def localinputs():
    p=list(paths())
    if len({str(v)for k,v in p})!=len(p):raise ValueError('duplicates')
    for label,path in p:
        k=choose(path);fields=[t for t in k if t];r=project(path,fields)
        yield label,k,r,log[str(path).replace(str(H),'PREVIOUS')]
def ids(staged=None):
    a=state()
    host=a['resolved'];b=a['buckets'];m=a['tic_map']
    known=defaultdict(set);fids=defaultdict(set);tids=defaultdict(set);tm=defaultdict(set)
    for x in host:
        h=x['target'];fids[x['archived']].add(h)
        for g in x['guard_dr3'].split('|'):known[g].add(h)
        for tic in x['guard_tic'].split('|'):
            if tic:tids[tic].add(h)
        if x['guard_2mass']:tm[x['guard_2mass']].add(h)
    for x in m:
        for h in known[x['likely_dr3']]:
            if x['dr2']:known[x['dr2']].add(h)
            if x['tic_2mass']:tm[x['tic_2mass']].add(h)
            tids[x['tic']].add(h)
    hname=[x['target']for x in host];n=len(hname);assert len(hname)==34
    geoms=np.array([[positions(num(s['ra16']),num(s['dec16']),num(s['pmra']),num(s['pmdec']),y)for s in host]for y in YEARS])
    matches=[];summary=[];proof={};total=0
    if staged:
        gcnsids=staged.index();collection=staged.inputs()
    else:
        gc=H.parent/'data/derived/gcns.parquet'
        gcnsids=pq.read_table(gc,columns=['source_id'],use_threads=False).column(0).to_pylist()
        collection=localinputs()
    exact=set(map(str,gcnsids));rounded=Counter(str(int(float(v)))for v in gcnsids)
    for label,k,r,receipt in collection:
        proof[label]=receipt;total+=len(r)
        vv=np.array([[num(x.get(k[2],'')),num(x.get(k[3],'')),num(x.get(k[4],''),0.),num(x.get(k[5],''),0.)]for x in r])
        ok=np.flatnonzero(np.isfinite(vv).all(axis=1)&(abs(vv[:,1])<=90)&(vv[:,0]>=0)&(vv[:,0]<=360))
        dists={};near=np.inf
        if len(ok):
            # If proper motion is unavailable or the published epoch is unspecified, coordinates are tested as provided.
            fixed=k[2] not in ('ra16','ra')or not k[4]or label.startswith('K2-')or label in ('prior-hosts','RV-N','RV-legacy','RV-NEID')
            for yr in ([2016.]if fixed else YEARS):
                star=positions(*vv[ok,:].T,yr);search=cKDTree(star)
                d,ref=search.query(geoms.reshape(-1,3));near=min(near,float(d.min())*206264.806247)
                close=search.query_ball_point(geoms.reshape(-1,3),400.1/206264.806247)
                for i,neighbors in enumerate(close):
                    hostidx=i%n
                    for s in neighbors:
                        dist=float(arc(geoms[i//n,hostidx],star[s]))
                        item=(int(ok[s]),hname[hostidx])
                        if item not in dists or dist<dists[item]:dists[item]=dist
        hits=Counter();hold=defaultdict(set)
        for i,x in enumerate(r):
            gid=norm(x.get(k[0],''));tic=norm(x.get(k[1],''));tw=x.get(k[6],'').upper().replace('2MASS','').strip().lstrip('J')
            if gid:
                hits['with_numeric_id']+=1
                if gid in exact:hits['in_gcns']+=1
                if gid not in exact and gid in rounded:hits['round_only_gcns']+=1
                if gid in rounded and rounded[gid]>1:hits['ambiguous_round']+=1
            keys={'id':known.get(gid,()),'tic':tids.get(tic,()),'tm':tm.get(tw,()),'rounded':fids.get(gid,())}
            for v,ls in keys.items():
                for name in ls:hold[i,name].add(v)
        for key,v in dists.items():
            if v<400.:hold[key].add('sky')
        for (i,name),via in sorted(hold.items()):
            x=r[i];gid=x.get(k[0],'');tic=x.get(k[1],'');tw=x.get(k[6],'')
            matches.append(dict(target=name,route=label,index=i,row_label=x.get(k[7],''),route_id=gid,tic=tic,tm=tw,via='|'.join(sorted(via)),sep=round(dists[(i,name)],4)if (i,name)in dists else'',decision='blocked metadata match'))
        summary.append(dict(route=label,n=len(r),coordinates=len(ok),id_column=k[0],id_coverage=hits['with_numeric_id'],id_found=hits['in_gcns'],round_only_gcns=hits['round_only_gcns'],ambiguous_round=hits['ambiguous_round'],near=round(near,4)if np.isfinite(near)else'',pairs=len(hold),hosts=len({h for j,h in hold})))
    print('metadata',len(summary),total,len(matches),sum(x['pairs']for x in summary))
    print('directed',Counter(x['target']for x in matches if x['route']in ('prior-TESS','hybrid','frontier','revisit','survey','ffi-actual','ridge','ffi2')))
    return summary,matches,proof
if __name__=='__main__':
    import sys
    a,b,pr=ids()
    if '--save'in sys.argv:
        for f,rows in [('routes.csv',a),('guard.csv',b)]:
            if (DST/f).exists():raise ValueError('existing')
            write(DST/f,rows)
        jwrite(DST/'route_inputs.json',pr)
    for x in b:
        if x['route']=='hybrid':print(x['target'],x['route_id'],x['tic'],x['via'])
