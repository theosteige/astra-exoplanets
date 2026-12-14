"""Compare discovery-only public period summaries and potential incremental HIRES counts."""
from hx_audit import *
SIGNALS='P_cand in_opt_hz in_cons_hz msini_me K_ms K_gp K_gp_ms known_flag alias_flag dlnl_gp dlnl_gp_exact dlnl_jit dlnl_white fap_hz score p K ll reduction good flag p_rot_cat p_rot prot_flag'.split()
def sources():
    for f in sorted(Path('../rv_coord/reports').glob('*peaks.csv')):yield f
    for name in ['carmenes_hz_candidates_all.csv','prong2_harps_hz_peaks.csv']:yield Path('../rv_neon/reports')/name
    for f in sorted(Path('../rv_infrared/reports').glob('*peaks*.csv')):yield f
    yield H/'results/rv_search/forecast/peaks.csv'
def refresh():
    check()
    full=read(HXR/'gcns.csv.gz');t19={t['id']:t for t in read(HXR/'t19_union.csv.gz')};guard={t['id']:t for t in read(HXR/'guard.csv.gz')}
    selected={t['id']:t for t in read(HXR/'priority.csv')};v=[aliases(selected.get(t['id'],t))for t in full];tree=cKDTree(np.vstack([np.array([pos(t,e)for t in full])for e in YEARS]));nt=len(full)
    by=defaultdict(set)
    for j,tags in enumerate(v):
        for s in tags:by[s].add(j)
    logs=[];rows=[];tks=defaultdict(Counter)
    def source(f,wanted):
        keys=[k for k in wanted if k in columns(f)]
        data=fieldlist(f,keys)
        logs.append(dict(file=f.name,fields=' '.join(keys),n=len(data),projection=sha(json.dumps(data,sort_keys=True,default=str).encode())))
        return data
    for s,k,inst in [('tks16','Name','Tel'),('tks20','TKS','Inst'),('tks24','TKS','Inst')]:
        for t in source(H/'data/rv'/(s+'.parquet'),[k,inst,'TOI']):
            z=str(t[k]).strip();keys0=labels_only(t)
            if z.isdigit():keys0.update(('HD'+z,'HIP'+z))
            for j in set().union(*(by[x]for x in keys0)):
                if str(t[inst]).lower()in ('hires','k','j','k2','keck','hires-post','hires-pre','hires_j','hires_k','hiresj','hiresk'):tks[j][s]+=1
    for f in sources():
        for t in source(f,NAMES+POSNS+['star_name','talor_name','cls_cps']+SIGNALS):
            r=coords(t);idx=set().union(*(by[x]for x in labels_only(t)))
            if r is not None:
                i=tree.query_ball_point(r,30./206265.);idx.update({j%nt for j in i})
            for j in idx:
                x=full[j];u=guard.get(x['id'],{});d=min(dist(pos(x,e),r)for e in YEARS)if r is not None else np.nan
                p=num(t.get('P_cand',t.get('p')));k=next((num(t.get(col))for col in ['K_gp_ms','K_gp','K_ms','K']if np.isfinite(num(t.get(col)))),np.nan)
                before=max(int(x['cls_n']),int(t19[x['id']]['n19']),int(x['t19_n']),max(tks[j].values(),default=0));extra=max(int(x['n25'])-before,0)
                k10=num(x['K10']);mass=10*k/k10*(p/np.sqrt(num(x['pin'])*num(x['pout'])))**(1/3)if k10>0. and p>0 else np.nan
                z=math.sqrt(extra/2)*k/3 if k>0 else np.nan
                rows.append(dict(id=x['id'],name=x['target_name'],source=f.name,sep=round(d,4),n25=x['n25'],n19=t19[x['id']]['n19'],nCLS=x['cls_n'],nTKS=max(tks[j].values(),default=0),apparent_diff=extra,period=p,model_K=k,proxy_mass=round(mass,3),proxy_hz=int(num(x['pin'])<=p<=num(x['pout'])),nominal_z=round(z,2),guard=u.get('usable','-'),**{k:t.get(k,'')for k in SIGNALS}))
    write(HXR/'known_tks.csv',[dict(id=full[j]['id'],name=full[j]['target_name'],**{k:counts.get(k,0)for k in ['tks16','tks20','tks24']})for j,counts in sorted(tks.items())if counts])
    write(HXR/'prior_inputs.csv',logs);write(HXR/'prior_comparison.csv.gz',rows)
    print(len(logs),'programmes',len(rows),'summary matches',len({t['id']for t in rows}),'objects')
    print('TKS',[(full[j]['target_name'],dict(k))for j,k in tks.items()if full[j]['id']in selected])
    for r in sorted([z for z in rows if z['apparent_diff']>0 and z['proxy_hz'] and z['proxy_mass']<12.],key=lambda z:-z['nominal_z'])[:12]:
        print(r['name'],r['source'][:15],round(r['period'],3),'Mproxy',r['proxy_mass'],'dN',r['apparent_diff'],'z',r['nominal_z'],'flag',r['known_flag'],r['alias_flag'],r['guard'])
    print('active directions',[(r['name'],r['source'])for r in rows if r['name']in ('GJ3470','HIP1532')])
if __name__=='__main__':refresh()
