"""Locked BP/RP window checks using the frozen red-star model."""
from epic211_xp_sources import *
sys.path.insert(0,str(FROZEN))
import xp_detector as xd
from run_holdout_test import synthetic_orbit_track,verify_frozen_lock
XC='source_id transit_id bp_obs_time rp_obs_time bp_pseudo_wavelength bp_flux bp_flux_error bp_masked_samples rp_pseudo_wavelength rp_flux rp_flux_error rp_masked_samples bp_gate rp_gate window_class bp_ccd_info_flags bp_ccd_proc_flags rp_ccd_info_flags rp_ccd_proc_flags bp_ac_window_centre bp_ac_ce bp_ac_rate rp_ac_window_centre rp_ac_ce rp_ac_rate'.split()
IC='source_id transit_id ccd_row scan_pos_angle sample_size_al'.split()
MODES=[('rp','shape'),('rp','anchored'),('bp','shape')]
SEPS=[40.,80.,120.,200.,300.,400.,500.]
def load(group,smoke=False):
    if not smoke:check()
    else:assert group=='learn'
    model,threshold,meta=xd.load_frozen_model(verify_frozen_lock()[0])
    r=roster()
    # A constant in the frozen training module names the wrong source.
    # Check the real target against both the assigned and decoded rows.
    assert HOST not in set(meta['cal_dev_source_ids'])
    assert set(meta['cal_dev_source_ids'])<=set(r['learn'].index)
    x=r[group]
    def decode(path,cols,ok):
        t=pq.ParquetFile(path).read(columns=cols,use_threads=False).to_pandas()
        assert set(t.source_id)<=set(ok) and t.source_id.dtype.kind in 'iu'
        return t
    def part(kind,cols):
        pieces=[]
        if group in ('learn','audit'):
            for rec in json.loads((HERE/f'{kind}_inputs.json').read_bytes()):
                assert rec['lock']==LOCK
                for name,h in rec['selected'].items():
                    if not name.startswith(group+'_'):continue
                    p=STORE/kind/name
                    assert sha(p)==h and HOST not in rec['sources'][group]
                    b=decode(p,cols,x.index)
                    assert sorted(b.source_id.unique())==rec['sources'][group]
                    pieces.append(b)
        else:
            for sid,row in x.iterrows():
                marker=OUT/f'{group}_{sid}.json'
                if not marker.exists():
                    assert group=='pairs' and str(sid)in json.loads((OUT/'pairs_errors.json').read_bytes())
                    continue
                a=json.loads(marker.read_bytes());assert a['id']==sid and a['lock']==sha(PLAN)
                if kind=='XpEpochSpectrum':
                    p=RAW/f'{sid}.parquet';assert sha(p)==a['sha256']
                elif group=='target':
                    [p]=(TOP/'ccd211/data').glob(f'target*_{HOST}_epoch_image.parquet')
                else:
                    [p]=(Path('cal211/data') if Path('cal211/data').exists() else TOP/'cal211/data').glob(f'pc*_{sid}_epoch_image.parquet')
                    assert sha(p)==row.parquet_sha256
                pieces.append(decode(p,cols,[sid]))
        return pd.concat(pieces,ignore_index=True)
    xp=part('XpEpochSpectrum',XC);im=part('EpochImage',IC)
    assert not xp.duplicated(['source_id','transit_id']).any()
    if group=='target':assert set(xp.source_id)=={HOST} and set(im.source_id)=={HOST}
    else:assert HOST not in set(xp.source_id)|set(im.source_id)
    if smoke:
        take=sorted(set(x.index)-set(meta['cal_dev_source_ids']))[:2]
        x=x.loc[take];xp=xp[xp.source_id.isin(take)];im=im[im.source_id.isin(take)]
    return model,x,{key:xd.extract_star_transits(xp,im,x,band=key) for key in ('rp','bp')}
def response(sc):
    y=np.array([sc[k]for k in ['z_emp','z_early_emp','z_late_emp']])
    return dict(z=y[0],early=y[1],late=y[2],z_model=sc['z_model'],
                pos=np.all(y>=[3.5,1.,1.]),neg=np.all(-y>=[3.5,1.,1.]),
                pos_high=np.all(y>=[4.5,2.,2.]),neg_high=np.all(-y>=[4.5,2.,2.]))
def write(name,t):
    p=OUT/(name+'.csv.gz')
    t.to_csv(p,index=False,float_format='%.11g',compression={'method':'gzip','mtime':0})
def finite(v):
    return {k:float(w) for k,w in v.items() if np.isfinite(w)}
def inspect(group,smoke=False):
    start=now();models,x,y=load(group,smoke)
    pairs=pd.read_csv(PRED)
    maps=[];directions=[];tracking=[];lost=[]
    for j,s in enumerate(sorted(x.index)):
        for band,mode in MODES:
            key=band+'_'+mode
            fit=xd.prepare_star(y[band][s],band=band) if y[band].get(s) else None
            if fit is None:
                lost.append(dict(sid=s,model=key,n=len(y[band].get(s,[]))));continue
            ws=xd.build_star_workspace(fit,models[band],mode=mode)
            z=xd.score_workspace_map(ws)
            rows=xd.summarize_map(z,ws)
            maps.append(dict(model=key,**rows))
            if group=='target':write('map_'+key,z)
            for rho in SEPS:
                for pa in range(15,360,60):
                    sc=xd.score_workspace_path(ws,rho,pa)
                    directions.append(dict(sid=s,model=key,rho=rho,pa=pa,**response(sc)))
            for a,rho in enumerate([80.,200.,350.,480.]):
                r,p=synthetic_orbit_track(ws['t'],rho,(67.*j+89.*a+23.)%360.)
                tracking.append(dict(sid=s,model=key,path='test',offset=rho,**response(xd.score_workspace_path(ws,r,p))))
            if group=='pairs':
                tab=pairs[pairs.source_id==s].sort_values('epoch_yr')
                assert len(tab)==13
                epoch=2010.+ws['t']/365.25
                r=1000.*np.interp(epoch,tab.epoch_yr,tab.sep_pred_arcsec)
                angle=np.unwrap(np.radians(tab.pa_pred_deg))
                p=np.degrees(np.interp(epoch,tab.epoch_yr,angle))
                for ang in (0.,180.):
                    tracking.append(dict(sid=s,model=key,path='published',offset=ang,control=x.loc[s].control_id,
                     rho=np.median(r),pa=np.median(p)%360,dg=x.loc[s].delta_g_est,
                     **response(xd.score_workspace_path(ws,r,p+ang))))
        if j%10==0:print(group,j,s,len(maps),flush=True)
    m,d,q=map(pd.DataFrame,(maps,directions,tracking))
    if smoke:
        for k,v in m.groupby('model'):
            ref=pd.read_csv(FROZEN/f'outputs/holdout_null_2d_{k}.csv').set_index('sid')
            np.testing.assert_allclose(v.max_z_emp,ref.loc[v.sid,'max_z_emp'],rtol=1.e-5)
        print('frozen smoke OK');return
    for label,t in [('maps',m),('fixed',d),('tracks',q)]:write(group+'_'+label,t)
    g=m[m.model=='rp_shape'];a=m[m.model=='rp_anchored']
    z=d[d.model=='rp_shape'];k=q[(q.model=='rp_shape')&(q.path=='test')]
    def fraction(t,field):
        return float(t[field].mean()) if len(t) else 1.
    val=dict(coverage=len(g)/len(x),anchored_coverage=len(a)/len(x))
    lim={'coverage':.90,'anchored_coverage':.90}
    for t,tag,field,limit in [(g,'map','pass_{}_emp',.05),(a,'anchored','pass_{}_emp',.05),
                               (z,'fixed','{}',.01),(k,'synthetic','{}',.02)]:
        for side in ('pos','neg'):
            lab=tag+'_'+side;val[lab]=fraction(t,field.format(side));lim[lab]=limit
    gates={k:bool(v>=lim[k] if 'coverage'in k else v<=lim[k])for k,v in val.items()}
    result=dict(lock=check(),utc=start,group=group,n=len(x),lost=lost,measured=val)
    if group=='audit':
        result.update(gates=gates,ok=all(gates.values()))
    if group=='pairs':
        pq0=q[(q.model=='rp_shape')&(q.path=='published')&(q.offset==0.)]
        result.update(recovered=pq0.loc[pq0.pos,'control'].tolist(),tested=len(pq0))
    if group=='target':
        result.update(positive=bool(len(g)and g.pass_pos_emp.any()),negative=bool(len(g)and g.pass_neg_emp.any()))
    name='audit_gates'if group=='audit'else group+'_summary'
    (OUT/(name+'.json')).write_bytes(emit(result));print(val,gates,flush=True)
def inject(group,smoke=False):
    models,x,y=load(group,smoke);libs=xd.load_static_template_libraries()
    mod=models['rp'];trials=[]
    for j,s in enumerate(sorted(x.index)):
        raw=y['rp'].get(s,[]);fit=xd.prepare_star(raw,band='rp')
        if fit is None:continue
        base=xd.build_star_workspace(fit,mod,mode='shape')
        dirs=np.arange(0.,360.,15.) if group=='target'else [(67*j+23)%360.]
        for pa in dirs:
            for r,dg in [(80,3),(100,3),(150,4),(200,4),(200,5),(300,5),(400,5),(400,6),(500,6),(500,7)]:
                terr=(pa+2.5)%360
                z0=xd.score_workspace_path(base,r,terr)['z_emp']
                for sign in (1,-1):
                    for variant,extra in [('standard',{}),('pull',dict(astrom_pull='full')),('empirical',dict(template_source='pyhammer'))]:
                        if group!='target' and variant!='standard':continue
                        seed=int((s+int(100*pa)+13*r+29*dg)%2147483647)
                        simulated=xd.inject_companion_raw(raw,fit,mod['disp_params'],libs,r,pa,dg,
                            band='rp',sign=sign,rng=np.random.default_rng(seed),**extra)
                        fs=xd.prepare_star(simulated,band='rp')
                        o=dict(pos=False,neg=False,pos_high=False,neg_high=False)
                        if fs is not None:
                            w=xd.build_star_workspace(fs,mod,mode='shape')
                            o=response(xd.score_workspace_path(w,r,terr))
                        trials.append(dict(sid=s,pa=pa,rho=r,dg=dg,sign=sign,variant=variant,z0=z0,valid=fs is not None,**o))
        if j%10==0:print(group,j,s,len(trials),flush=True)
    a=pd.DataFrame(trials);a['recovered']=np.where(a.sign==1,a.pos,a.neg)
    a['strong']=np.where(a.sign==1,a.pos_high,a.neg_high)
    if not smoke:write(group+'_injections',a)
    print(a.groupby(['variant','rho','dg','sign']).recovered.mean().unstack('sign').round(3))
if __name__=='__main__':
    group=sys.argv[1]
    if group=='learn':inspect(group,True);inject(group,True)
    else:
        assert group in ('pairs','audit','target')
        if group=='target':assert (OUT/'audit_gates.json').exists()and(OUT/'pairs_summary.json').exists()
        inspect(group)
        if group!='pairs':inject(group)
