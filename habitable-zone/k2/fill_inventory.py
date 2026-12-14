"""Static census of FFI-only coverage for untouched K2 returns. No measured data access."""
from singlefold_catalog import visits
from host_inventory import highres
from imaged_inventory import *
from singlefold_catalog import table,KEYS
from extended19_guard import add
from scipy.spatial import cKDTree


def prior_stars(pre,extended_sample=False):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    x=read(D/'singlefold/sample.csv')
    assert len(x)==640 and x.epic.is_unique and x.tid.is_unique
    p=pre/'data/index/coordinates.parquet'
    y=pd.read_parquet(p,columns=['tic','ra','dec','sector'],use_threads=False)
    counts=y.groupby('tic').sector.nunique()
    if extended_sample:
        a=read(D/'singlefold/potential.csv').merge(read(D/'singlefold/overlaps.csv')[['epic','external_overlap','k2_excluded']],on='epic')
        assert len(a)==997
        x=a[~a.epic.isin(x.epic)&~a.external_overlap&~a.k2_excluded&~a.known].copy()
        x['later']='reserved'
        x['external_use']='forbidden'
    q=x[~x.tid.astype(int).isin(counts.index)].copy().reset_index(drop=True)
    assert set(q.train)<= {5,6}and set(q.test)<={16,17,18}
    assert set(q.external_use)=={'forbidden'}and set(q.later)=={'reserved'}
    q['alias_risk']=(q.tic_gaia.notna()&q.Gaia.notna()&(q.Gaia!=q.tic_gaia))
    q['catalog_gaia']=q.Gaia
    q['tm']=q.tmag
    q['imaging']=q.epic.map(read(D/'host_inventory/census.csv.gz').set_index('epic').imaged)
    a=tic_catalog()
    g=pd.read_csv(D/'stellar.csv',dtype={'ID':str,'GAIA':str,'TWOMASS':str})
    g['tid']=g.ID.astype(str)
    a=pd.concat([a,g],ignore_index=True).drop_duplicates('tid').set_index('tid')
    for col,key in (('pmra','pmRA'),('pmdec','pmDEC'),('plx','plx'),('e_plx','e_plx'),('tra','ra'),('tdec','dec'),
                    ('Kmag','Kmag'),('Jmag','Jmag'),('tic_radius','rad'),('tic_mass','mass'),('tic_blend','contratio'),
                    ('tic_teff','Teff'),('tic_mag','Tmag'),('tic_lum','lum')):
        q[col]=pd.to_numeric(q.tid.map(a[key]),errors='coerce')
    q['tic_gaia']=q.tid.map(a['GAIA']).astype('string').str.replace(r'\.0$','',regex=True)
    q['tic_2mass']=q.tid.map(a['TWOMASS'])
    q['epic_gaia']=q.Gaia
    q['Gaia']=q.Gaia.fillna(q.tic_gaia).fillna(q.catalog_gaia)
    q['tic_issue']=q.tid.map(a.duplicate_id).notna()|q.tid.map(a.disposition).notna()
    q['dgaia']=(q.tic_gaia.notna()&q.Gaia.ne(q.tic_gaia)).fillna(False)
    q['d2mass']=(q.tic_2mass.notna()&q.tm_name.str.split('J').str[-1].ne(q.tic_2mass)).fillna(False)
    q['pm_sep']=np.minimum.reduce([np.hypot((q.ra-q.tra)*3600*np.cos(np.deg2rad(q.dec))-k*q.pmra.fillna(0)/1000.,
                                            (q.dec-q.tdec)*3600-k*q.pmdec.fillna(0)/1000.)for k in (-16.,-.5,0.,4.,10.,16.)])
    q['blend']=q.blend.fillna(q.tic_blend)
    q['mk']=q.Kmag+5*np.log10(q.plx.where(q.plx>0.)/100.)
    q['mkr']=1.9515-.352*q.mk+.0168*q.mk*q.mk
    q['mkm']=10**np.polynomial.polynomial.polyval(q.mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    q['dsize']=abs(q.mkr/q.r-1.)
    return q,y


def audit(pre,root,extended_sample=False):
    q,all_sky=prior_stars(pre,extended_sample)
    v,g,f,prior=tess(root,pre,q)
    print('Candidate directions, exposures, prior TESS',len(q),len(f),len(prior),flush=True)
    assert not len(f) and (v.n_short==0).all()

    x,z,m=extended(v,pre,root)
    print('Initial exclusion audit complete',flush=True)
    masks=m['guards']
    def check(label,cat,cols,path=None,limit=315.,moving=False,own=False):
        if own:
            cat=cat[~cat.epic.isin(x.epic)]
        n=len(cat)
        if moving:
            u,w=cols[-2:]
            for col in (u,w,'pmra','pmdec'):cat[col]=pd.to_numeric(cat[col],errors='coerce')
            epochs=[]
            for dt in (-16.,0.,1.5,6.5,11.,13.):
                b=cat.copy()
                b[u]=cat[u]+dt*cat.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(cat[w])))
                b[w]=cat[w]+dt*cat.pmdec.fillna(0.)/3.6e6
                epochs.append(b)
            cat=pd.concat(epochs,ignore_index=True)
        sep,dup,bad=guard(x,cat.copy(),cols,limit,AGES)
        z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
        masks[label]=dict(n=n,limit=limit,sha256=sha(path.read_bytes())if path else None,
              moving=moving,blocked=int(bad.sum()),exact_targets_removed=own)
    for label,src in [('K2primary',D/'sample.csv'),('K2extra',D/'external/sample.csv'),
                      ('K2single',D/'singlefold/sample.csv'),('K2coherent',D/'coherent/sample.csv')]:
        check(label,table(src,KEYS),KEYS,src,own=True)
    for label in ('block19','extended19','unused19','faint19'):
        src=D/label/'sample.csv'
        check(label,table(src,KEYS),KEYS,src)
    check('earlier',prior,(None,'tic',None,'ra','dec'),pre/'data/index/coordinates.parquet')
    masks['earlier']['allocated_ids']=sha(('\n'.join(sorted(prior.tic))+'\n').encode())
    parentdir=root/'astra-exoplanets/habitable-zone'
    for name,path,move,lim in [
        ('revisit',parentdir/'revisit/allocation.csv.gz',True,315.),
        ('temper',parentdir/'temper/roster.csv.gz',False,315.),
        ('UVES',root/'outer/uves/identities.csv',True,400.),
        ('HIRES',root/'outer/hires25/priority.csv',True,400.),
        ('gaiaultra',root/'outer/gaiaultra/directions.csv.gz',True,400.),
        ('trappists',root/'outer/trappists/stars.csv',True,400.)]:
        add(x,z,m,name,path,move,lim)
    plain=(None,None,None,'ra','dec')
    master=(None,'tic','source_id','ra','dec')
    kepler=(None,'TIC','GaiaDR3','ra','dec')
    for label,path,cols in [
        ('parent_kepler',parentdir/'kepler/roster.csv.gz',plain),
        ('frontier',parentdir/'frontier/stars.csv.gz',master),
        ('resolved',root/'ttv/resolved/metadata.csv',kepler),
        ('eclipse',root/'ttv/eclipse/guard.csv',plain),
        ('gap',root/'ttv/gap/metadata.csv',kepler),
        ('proposal',root/'ttv/gap/proposal.csv',kepler),
        ('portable',root/'ttv/portable/sample.csv',plain),
        ('side',root/'ttv/side/roster.csv',(None,None,'source_id','ra','dec')),
        ('FFIused',root/'ttv/ffi_footprint.csv',master),
        ('FFIexclude',root/'ffi/EXCLUSIONS.csv',(None,None,'source_id','ra','dec')),
        ('FFIextra',root/'ffi/field_supplement.csv',plain),
        ('outerMC',root/'outer/mearth/qualified.csv.gz',plain),
        ('outerCHEOPS',root/'outer/cheops/matched.csv',(None,'tic',None,'ra','dec')),
        ('outerKstars',root/'outer/kbridge/stars.csv',('epic','tic','gaia','ra','dec')),
        ('NGTSfinal',root/'ttv/ngts/roster.csv',plain),
        ('superstamp',D/'superstamp/clusters.csv',KEYS)]:
        cat=table(path)
        if label=='frontier':cat=cat[cat.tier!='check'].copy()
        if label=='FFIused':
            assert sha(path.read_bytes())==FOOTPRINT
            cat=cat.assign(tic=cat.tic.str.split()).explode('tic').reset_index(drop=True)
        check(label,cat,cols,path,moving=label in ('frontier','FFIused'))
    for name in ('nearby','new_near','other_near','more_hosts','short_hosts'):
        src=pre/('results/'+name+'.csv')
        cat=table(src)
        keys=(None,'tic','source_id','ra16','dec16')if 'ra16'in cat else(None,'tic',None,'ra','dec')
        check('past_'+name,cat,keys,src,moving='ra16'in cat)
    # Never remove any exact match in return campaign ledgers.
    old=visits(root)
    check('all_late_visits',old,KEYS)
    check('all_old_reservations',table(D/'singlefold/reservations.csv'),KEYS,D/'singlefold/reservations.csv')
    for label in ('imaged','drift','peer','relay'):
        src=D/label/'sample.csv'
        cat=table(src)
        if 'ra'not in cat:cat=cat.assign(ra=cat.ra16,dec=cat.dec16)
        check('recent_'+label,cat,KEYS,src,moving='pmra'in cat)
    check('opal',table(root/'ttv/opal/metadata.csv'),kepler,root/'ttv/opal/metadata.csv')
    for label,path,cols in [
        ('opal_final',root/'ttv/opal/roster.csv',kepler),
        ('elongated0',root/'ttv/elongated/design.csv',plain),
        ('elongated1',root/'ttv/elongated/metadata.csv',kepler),
        ('elongated2',root/'ttv/elongated/roster.csv',kepler)]:
        check(label,table(path),cols,path,limit=400.)
    for label,path in [('innerhosts',root/'outer/innerhosts/identity.csv'),('ultrafaint',root/'outer/ultrafaint/roster.csv')]:
        cat=table(path)
        if label=='innerhosts':cat=pd.concat([cat,cat[cat.tic.eq('12652442')].assign(tic='471012250')],ignore_index=True)
        check(label,cat,(None,'tic','source_id','ra16','dec16'),path,limit=400.,moving=True)
    check('old_controls',table(Path('findings/secondary/212609826/combined/detector_controls.csv')),
          ('epic',None,None,'ra','dec'),Path('findings/secondary/212609826/combined/detector_controls.csv'))
    # All other high-cadence sky directions. Candidate-to-candidate proximity
    # and identity are already checked separately as peers.
    active=all_sky[~all_sky.tic.isin(x.tid.astype(int))].drop_duplicates(['tic','ra','dec'])
    check('other_two_min',active,(None,'tic',None,'ra','dec'),pre/'data/index/coordinates.parquet')
    names=[k for k in masks if k!='FFIinitial']
    x['nearest']=z[[k+'_arcsec'for k in names]].min(axis=1)
    x['duplicate']=z[[k+'_duplicate'for k in names]].any(axis=1)
    x['exclusions']=['|'.join(k for k in names if row[k] or row[k+'_arcsec']<max(masks[k]['limit'],315.)+r)
                     for r,row in zip(x['pad'],z.to_dict('records'))]
    x['clear']=x.exclusions.eq('')&~x.prior_tic&~x.duplicate
    x['clear_k2']=~x.exclusions.str.contains('K2|prior|peers|block19|extended19|unused19|faint19|controls')
    x['released_files']=x.alternate_product
    x['catalog_alert']=x.epic.map(table(D/'optics/excluded.csv').set_index('epic').reason)
    prior=pd.read_csv(pre/'results/ps_compact.csv',dtype=str,usecols=['pl_name','tic','pl_orbper','tran_flag','gaia_dr3_id'])
    prior=prior[prior.tic.isin(x.tid)].copy()
    prior['flag']=prior.pl_name+'('+prior.pl_orbper+' d)'
    x['archived_planets']=x.tid.map(prior.groupby('tic').flag.agg('|'.join))
    m['static_ps']=dict(sha256=sha((pre/'results/ps_compact.csv').read_bytes()),references=int(len(prior)))
    x=x.drop(columns=['pass_guard','outside','alternate_product'])
    m.update(label='Static feasibility only on previously used C5 or C6 singlefold discoveries',
             accepted=int(x.clear.sum()),scope='No new measurement authorized. Prior restrictions unchanged.',
             policy='315 arcsec with motion padding plus RV guards at 400 arcsec. Retain all reserved or released later visits. Remove exact previous discovery selves only. No other high-cadence stars in field.')
    x['identity']=(~x.tic_issue&~x.alias_risk&~x.dgaia&~x.d2mass&(x.pm_sep<2.)&(x.dsize<.20)&(x.blend<=.20)&x['flags'].isna())
    x['eligible']=(x.n_geom>0)&x.clear&x.identity&x.prior.eq('')&x.archived_planets.isna()&x.catalog_alert.isna()
    m['eligible']=int(x.eligible.sum())
    return x,z,m,old,g,f


if __name__=='__main__':
    extra='--extended'in sys.argv
    x,z,m,old,g,f=audit(Path(sys.argv[1]),Path(sys.argv[2]),extra)
    print('Current count',len(x),len(f),x.clear.sum(),x.eligible.sum())
    print('Exclusions',x.exclusions.value_counts(dropna=False).to_dict())
    print(x[x.eligible].nsmallest(30,'tm')[['epic','tid','train','test','geom','tm','r','prv','identity','clear','eligible','exclusions']].round(3).to_string(index=False))
    path=Path('tmp/fill_more'if extra else 'tmp/fill');path.mkdir(exist_ok=True)
    for label,df in [('disposition',x),('guards',z),('reservations',old),('projected',g),('tess',f)]:
        df.to_csv(path/(label+'.csv'),index=False,float_format='%.14g')
    (path/'audit.json').write_text(json.dumps(m,indent=2)+'\n')
