"""Cross-check K2 host follow-up candidates against the live static allocation tables."""
from imaged_inventory import *
from singlefold_catalog import table,KEYS
from extended19_guard import add
from scipy.spatial import cKDTree


def audit(pre,root):
    q,p=parent()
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
    m.update(label='Known K2 host or archival imaging. Static assessment only.',accepted=int(x.clear.sum()),
             policy='315 arcsec plus maximum target proper motion. 400 arcsec for separate RV programs. Remove the science stars themselves from their earlier K2 discovery rosters. Symmetric peer checks. Exact TESS identity exclusions. FFIinitial is a broad geometry list, replaced by FFIused.')
    m['note']='The public PS and K2 catalog entries are prior known signals. No new exposure is recognized from a catalog entry alone.'
    for key in ('references',):
        assert str(Path.home()) not in str(m[key])
    return x,z,m,p,g,f


def summarize(v):
    for role,g in v.groupby('roster'):
        x=g[g.clear]
        print(role,len(g),'clear',len(x),'inner',sum(x.inner_small),'imaged',sum(x.ao),'both',sum(x.inner_small&x.ao))
    print(v[v.inner_small&v.ao].sort_values('prv')[['epic','tid','prv','train','test','short','clear','exclusions','flags']].round(2).to_string(index=False))
    print('clear inner candidates',v[v.inner_small&v.clear][['epic','tid','prv','tm','short','clocks','imaged','clear_k2']].sort_values('prv').round(2).to_string(index=False))


if __name__=='__main__':
    Path('tmp/fresh').mkdir(exist_ok=True,parents=True)
    x,z,m,p,g,f=audit(Path(sys.argv[1]),Path(sys.argv[2]))
    summarize(x)
    for name,a in [('candidates',x),('guards',z),('planets',p),('geometry',g),('receipts',f)]:
        a.to_csv('tmp/fresh/'+name+'.csv',index=False,float_format='%.14g')
        if '--save'in sys.argv:emit(DEST/(name+'.csv.gz'),a)
    Path('tmp/fresh/audit.json').write_text(json.dumps(m,indent=2)+'\n')
    if '--save'in sys.argv:pin(DEST/'audit.json',(json.dumps(m,indent=2)+'\n').encode())
