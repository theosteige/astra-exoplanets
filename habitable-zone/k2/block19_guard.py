"""Optional simultaneous allocation inventory. No time-series data or image reads."""
from pathlib import Path
import sys,json,re
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from block19_catalog import A,D,BASE,DEST,preselect,read,emit,pin,sha
from host_inventory import apply_masks,KEYS
from nearby_catalog import guard,prior_hits,sph
from return19_catalog import NAMES
from singlefold_catalog import table
from tail19_plan import geometry
from reseed_catalog import AGES


def extended(x,pre,root):
    x=geometry(x)
    x,z,visits,meta=apply_masks(pre,root,x)
    # Recompute K2blocked and prior, excluding only the exact discovery
    # stars. Reject all other stars in these catalogs, including all peers.
    def add(label,cat,cols,path=None,limit=315.):
        sep,dup,bad=guard(x,cat.copy(),cols,limit,AGES)
        z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
        meta[label]=dict(n=len(cat),limit=limit,sha256=sha(path.read_bytes())if path else None,
                              blocked=int(bad.sum()))
    path=BASE/'sample.csv'
    b=table(path,KEYS)
    add('K2blocked',b[~b.epic.isin(x.epic)],KEYS,path)
    add('prior',visits[~visits.epic.isin(x.epic)],KEYS)
    # Symmetric nearest-neighbor exclusion before selecting any of this batch.
    w=sph(x,'ra','dec')
    dist,neighbor=cKDTree(w).query(w,k=2,workers=1)
    sep=3600*np.rad2deg(2.*np.arcsin(np.clip(dist[:,1]/2.,0.,1.)))
    z['peers_arcsec']=np.round(sep,3)
    z['peers_duplicate']=np.logical_or.reduce([x[field].duplicated(keep=False)&x[field].notna()for field in
                                               ('Gaia','tid','tm_name')])
    z['peers']=(z.peers_arcsec<315.+x['pad']+x['pad'].to_numpy()[neighbor[:,1]])|z.peers_duplicate
    meta['peers']=dict(n=len(x),limit=315.,blocked=int(z.peers.sum()))
    plain=(None,None,None,'ra','dec')
    for label,file,keys,limit in [
          ('K2tail',D/'tail19/sample.csv',KEYS,315.),
          ('K2return',D/'return19/sample.csv',KEYS,315.),
          ('K2reseed',D/'reseed/sample.csv',KEYS,315.),
          ('K2precision',D/'precision/sample.csv',KEYS,315.),
          ('NGTS_physical',root/'ttv/ngts/mirror/all_guard.csv',plain,315.),
          ('NGTS_labels',root/'ttv/ngts/mirror/verified.json',plain,315.),
          ('ridge',root/'ttv/ridge/roster.csv',(None,'tic','source_id','ra','dec'),315.),
          ('kepler',root/'ttv/sample.csv',plain,315.),
          ('kepler_1',root/'ttv/singles/roster.csv',(None,'TIC','Gaia','ra','dec'),315.),
          ('kepler_2',root/'ttv/frontier/roster.csv',(None,'TIC','GaiaDR3','ra','dec'),315.),
          ('kepler_3',root/'ttv/bonus/roster.csv',(None,'TIC','source_id','ra','dec'),315.),
          ('kepler_4',root/'ttv/short/metadata.csv',(None,'TIC','GaiaDR3','ra','dec'),315.),
          ('CORALIE',root/'outer/coralie/grouped.csv',plain,400.),
          ('SPIRou',root/'outer/spirou/guard.csv',(None,'tic','source_id','ra16','dec16'),400.),
          ('NIRPS',root/'outer/nirps/scope.csv',(None,'tic','source_id','ra16','dec16'),400.)]:
        cat=pd.read_json(file)if file.suffix=='.json'else table(file)
        if label=='SPIRou':
            cat=cat[cat.target_name.isin(NAMES)]
            assert set(cat.target_name)==NAMES
        if label=='NIRPS':
            assert len(cat)==5
            cat=cat.assign(tic=cat.all_tics.str.split()).explode('tic').reset_index(drop=True)
            assert {'404715018','471011166'}<=set(cat.tic)
        if label in ('SPIRou','NIRPS','ridge'):
            r,d=keys[-2:]
            moving=[]
            for dt in (-16.,0.,6.,11.,13.):
                a=cat.copy()
                a[r]=cat[r].astype(float)+dt*pd.to_numeric(cat.pmra,errors='coerce').fillna(0.)/(3.6e6*np.cos(np.deg2rad(cat[d].astype(float))))
                a[d]=cat[d].astype(float)+dt*pd.to_numeric(cat.pmdec,errors='coerce').fillna(0.)/3.6e6
                moving.append(a)
            cat=pd.concat(moving,ignore_index=True)
        add(label,cat,keys,file,limit)
    x=x.drop(columns=['exclusions','overlap'])
    x['nearest']=z[[v for v in z if v.endswith('_arcsec')]].min(axis=1)
    x['duplicate']=z[[v for v in z if v.endswith('_duplicate')]].any(axis=1)
    x['outside']=z[list(meta)].any(axis=1)
    x['prior'],refs=prior_hits(x,pre/'ref',root/'refs')
    # The only permissible K2 payload on each science target is the
    # preexisting censored K2SFF text and its receipt.
    ids=set(x.epic)
    info=defaultdict(set)
    for p in A.rglob('*'):
        rel=str(p.relative_to(A))
        if rel.startswith('blocked/'):continue
        for e in re.findall(r'(?<!\d)2\d{8}(?!\d)',rel):
            if e in ids:info[e].add(rel.split('/')[0])
    x['alternate_product']=['|'.join(sorted(info[e]))for e in x.epic]
    x['pass_guard']=(~x.duplicate)&(~x.outside)&(x.nearest>=315.+x['pad'])&x.prior.eq('')&x.alternate_product.eq('')&(x.two_min==0)
    note=dict(label='One K2SFF visit with an existing censor. No new exposures.',
         guards=meta,references=refs,candidates=len(x),accepted=int(x.pass_guard.sum()),
         policy='315 arcsec plus motion. Additional 400 arcsec for CORALIE, SPIRou and NIRPS. Requested K2 star itself excluded only from its K2 parent and prior access table. Symmetric peer rejection.',
         files_only='Checked for any additional science EPIC in K2 archive filenames. No outside payloads read.')
    return x,z,note


def main(pre,root,save):
    s=preselect();print('Geometry selected',len(s),flush=True)
    x,z,meta=extended(s,pre,root)
    a=x[x.pass_guard]
    print('admitted',len(a),'1.6 radius',sum(a.limiting_r<=1.6),'imaging',sum(a.imaging.notna()),
          '3+ sectors',sum(a.n>=3),'4+ sectors',sum(a.n>=4),'recent Venus under 12 d',sum(a.prv<12.),flush=True)
    print('guards',[(k,v['blocked'])for k,v in meta['guards'].items()if v['blocked']],flush=True)
    print(a[['epic','tid','train','prv','n','k2_earth','tess_earth','limiting_r']].head(12).round(2).to_string(index=False))
    if save:
        emit(DEST/'candidates.csv.gz',x)
        emit(DEST/'overlaps.csv.gz',z)
        pin(DEST/'provenance.json',(json.dumps(meta,indent=2)+'\n').encode())


if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),'--save'in sys.argv)
