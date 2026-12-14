"""Cross-check repeated K2 campaigns against the live static allocation tables."""
from imaged_inventory import *
from singlefold_catalog import table,KEYS
from extended19_guard import add
from scipy.spatial import cKDTree


RUN=Path('tmp/phot079')
def audit(pre,root):
    q=pd.read_csv(RUN/'unexposed.csv',dtype={'epic':str,'tid':str,'Gaia':str,'train':str})
    b=pd.read_csv('design/sample.csv',dtype=str)
    q=q.drop(columns='ntic').merge(b[['epic','ra','dec','ntic','tid']].rename(columns=dict(ra='ra_ep',dec='dec_ep',tid='tic_origin')),on='epic',validate='one_to_one')
    assert len(q)>0 and q.epic.is_unique and set(q.train)<= {'5','6','5 18'}
    q['idproof']=q.tid.eq(q.tic_origin)&q.Gaia.notna()
    q['ntic']=q.ntic.astype(int)
    q['tra']=q.ra;q['tdec']=q.dec;q['tm']=q.Tmag
    q['epochcheck']=np.minimum.reduce([np.hypot((q.ra-q.ra_ep.astype(float))*3600*np.cos(np.deg2rad(q.dec))+k*q.pmra.fillna(0)/1000.,
                              (q.dec-q.dec_ep.astype(float))*3600+k*q.pmdec.fillna(0)/1000.)for k in (0.,15.5,16.,17.5)])
    assert q.epic.is_unique
    v,g,f,prior=tess(root,pre,q)
    print('Candidate directions, exposures, prior TESS',len(q),len(f),len(prior),flush=True)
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
    # Keep all K2 pre-existing directions except assigned D visits on this exact target.
    from singlefold_catalog import visits
    v0=table(RUN/'late.csv')
    confirmed_open=set(v0.epic)
    same=v0[v0.epic.isin(x.epic)]
    treatment=[]
    for row in same.itertuples():
        rec=x.loc[x.epic.eq(row.epic)].iloc[0]
        seen=set(v.split('_')[0]for v in row.reasons.split('|'))
        assert seen.issubset(set(rec.train.split())) and str(rec.test)not in seen
        treatment.append(dict(epic=row.epic,train=rec.train,separate_return=int(rec.test),prior=row.reasons))
    m['intentional_repeats']=treatment
    check('unmasked_prior',v0,KEYS,RUN/'late.csv',own=True)
    check('K2reseed',table(D/'reseed/sample.csv'),KEYS,D/'reseed/sample.csv',own=True)
    check('K2serendip',table(D/'serendip/guards64.csv'),('epic','tid','Gaia','ra16','dec16'),D/'serendip/guards64.csv',moving=True)
    for code in ('left19','triplet'):
        src=D/code/'sample.csv'
        check('K2'+code,table(src),KEYS,src)
    mp=(None,'tic','source_id','ra16','dec16')
    for name in ('yields','neid4'):
        src=root/('outer/'+name+'/stars.csv')
        check(name,table(src),mp,src,moving=True,limit=400.)
    for name in ('companion','wide','binary'):
        src=root/('ttv/'+name+'/'+('pairs.csv'if name=='binary'else'identity.csv'))
        check(name,table(src),plain if name=='binary'else(None,'TIC','source_id','ra16','dec16'),src,moving=name!='binary',limit=400.)
    src=root/'ttv/binary/field_guard.csv'
    check('binary_fields',table(src),(None,None,'GaiaDR3','ra16','dec16'),src,moving=True,limit=400.)
    src=root/'outer/kpf/aliases/k01_tic.csv'
    star=table(src).rename(columns={'RAJ2000':'ra','DEJ2000':'dec','pmRA':'pmra','pmDE':'pmdec'})
    check('hd166620',star,(None,'TIC','GAIA','ra','dec'),src,moving=True,limit=400.)
    for name in ('ps','toi','ctoi'):
        src,cols={'ps':('results/ps_compact.csv',(None,'tic','gaia_dr3_id','ra','dec')),
                 'toi':('ref/nasa_toi.dat',(None,'tid',None,'ra','dec')),
                 'ctoi':('ref/exo_ctoi.dat',(None,'TIC ID',None,'RA','Dec'))}[name]
        check('index_'+name,table(pre/src),cols,pre/src,limit=90.)
    paths=[('blocked',D/'blocked/sample.csv'),('imaged',D/'imaged/sample.csv'),
           ('drift',D/'drift/sample.csv'),('relay',D/'relay/sample.csv'),('fill',D/'fill/sample.csv'),
           ('fillpix',D/'fill_pixels/sample.csv'),('track',D/'fill_track/sample.csv'),
           ('trackpos',D/'fill_track/positive.csv'),('inventory',D/'host_inventory/census.csv.gz')]
    for name,src in paths:
        cat=table(src)
        move='ra16'in cat and 'pmra'in cat
        keys=('epic','tid','Gaia'if 'Gaia'in cat else None)+(('ra16','dec16')if move else('ra','dec'))
        check('extra_'+name,cat,keys,src,moving=move,own=(name=='drift'))
    for n in ('ultrafaint/roster','innerhosts/identity','outerrv/local','spjoint/stars','joint725/stars','xm/priority'):
        path=root/'outer'/(n+'.csv');cat=table(path)
        if n.startswith('innerhosts'):
            alias=cat[cat.tic.eq('12652442')].assign(tic='471012250')
            cat=pd.concat([cat,alias],ignore_index=True)
        check(n.replace('/','_'),cat,(None,'tic','source_id','ra16','dec16'),path,moving=True,limit=400.)
    for n in ('opal/roster','opal/metadata','resonance/roster','elongated/roster','interior/roster',
              'interior/design','interior/potential_controls'):
        path=root/'ttv'/(n+'.csv')
        cat=table(path)
        keys=(None,'TIC'if 'TIC'in cat else None,'GaiaDR3'if 'GaiaDR3'in cat else None)
        keys+=(('ra','dec')if 'ra'in cat else ('_RA','_DE'))
        check(n.replace('/','_'),cat,keys,path,limit=400.)
    # Every included primary and neighboring direction was assigned the
    # same visits in the original K2 roster. Intra-component distance,
    # duplicate and role checks are enforced by census.py.
    for name,src,cols,move in [
        ('K2compacts',D/'compacts/footprints/members.csv',('epic','tid','Gaia','ra16','dec16'),True),
        ('K2twovisit',D/'twovisit/footprints/members.csv',('epic','tid','Gaia','ra16','dec16'),True),
        ('spectators',D/'spectators/footprints/members.csv',KEYS,False),
        ('spectators_extra',Path('tmp/spectators/member.csv'),KEYS,False),
        ('fill_period',D/'fill_return/control_stars.csv',('epic','tid',None,'ra','dec'),False),
        ('fill_chall',D/'fill_return/challenge/independent.csv',('epic','tid',None,'ra','dec'),False),
        ('cascade',root/'ttv/cascade/pairs.csv',plain,False),
        ('repeat079',D/'repeat079/passages.csv',('epic','tid','Gaia','ra','dec'),True),
        ('interlock',D/'interlock/audit/member.csv.gz',KEYS,False),
        ('xrayrv',root/'outer/xrayrv/stars.csv',mp,True),
        ('ropes',root/'outer/ropes/stars.csv',mp,True),
        ('conservative',root/'ttv/conservative/pairs.csv',plain,False),
        ('innerguard',root/'ttv/innerguard/pairs.csv',plain,False),
        ('fallback',root/'ttv/fallback/pairs.csv',plain,False),
        ('remnant_fields',root/'ttv/remnant/field_guard.csv',(None,None,'GaiaDR3','ra16','dec16'),True),
        ('GJ649',root/'outer/outerrv/hosts.csv',mp,True),
        ('pairir',root/'outer/pairir/stars.csv',mp,True),
        ('remnant',root/'ttv/remnant/proposal.csv',plain,False),
        ('RVextra',root/'outer/novelrv/stars.csv',mp,True),
        ('Gl445',root/'outer/spirou/guard.csv',mp,True),
        ('relayKIC',root/'ttv/relay/proposal.csv',plain,False),
        ('far1',parentdir/'far/far1/stars.csv',mp,True),
        ('prior_deep',D/'deep/sample.csv',KEYS,False)]:
        cat=table(src)
        if name=='K2compacts':
            cat=cat[cat.group_clear.eq('True')].copy()
        if name=='GJ649':
            cat=cat[cat.tic.eq('236743275')].rename(columns=dict(ra='ra16',dec='dec16',sy_pmra='pmra',sy_pmdec='pmdec',gaia_dr3_id='source_id'))
            assert len(cat)==1
        if name=='Gl445':
            cat=cat[cat.tic.eq('358615829')]
            assert len(cat)>=1
        if name=='RVextra':
            cat=pd.concat([cat,cat[cat.tic.eq('12652442')].assign(tic='471012250')],ignore_index=True)
        check(name,cat,cols,src,limit=400.,moving=move)
    names=[k for k in masks if k not in ('FFIinitial','peers')]
    assert not z.peers_duplicate.any(),x.loc[z.peers_duplicate,['epic','tid','Gaia']]
    x['nearest']=z[[k+'_arcsec'for k in names]].min(axis=1)
    x['duplicate']=z[[k+'_duplicate'for k in names]].any(axis=1)
    x['exclusions']=['|'.join(k for k in names if row[k] or row[k+'_arcsec']<max(masks[k]['limit'],400.)+r)
                  for r,row in zip(x['pad'],z.to_dict('records'))]
    x['raw_clear']=x.exclusions.eq('')&~x.prior_tic&~x.duplicate&x.alternate_product.ne('')
    x['clear']=x.raw_clear&x.prior.eq('')&x.idproof&(x.ntic==1)&(x.epochcheck<2.)
    x['group_clear']=x.clear.groupby(x.component).transform('all')
    m.update(group_clear=int(x.group_clear.sum()),label='Existing first K2 visits only. Static assessment.',accepted=int(x.clear.sum()),
             policy='400 arcsec plus maximum motion at every member, 405 arcsec connected components of original K2 across all epoch pairs. No mutual primary exposures, no overlapping held-out tests. Original locks apply to every member. This initial strict gate requires every other survey to clear every member. A separate stratum will permit prior TESS only and will exclude every TESS sector and product. New return workflows require separate seals. Exact TESS identity exclusions. FFIinitial is a broad geometry list, replaced by FFIused.')
    return x,z,m,g,f
if __name__=='__main__':
    x,z,m,g,f=audit(Path(sys.argv[1]),Path(sys.argv[2]))
    for key,a in [('guarded',x),('guard',z),('positions',g),('files',f)]:a.to_csv(RUN/(key+'.csv'),index=False,float_format='%.14g')
    (RUN/'inputs.json').write_text(json.dumps(m,indent=2)+'\n')
    print(x.groupby(['primary','raw_clear','clear','group_clear']).size())
    print(x.exclusions.value_counts().head(12))
