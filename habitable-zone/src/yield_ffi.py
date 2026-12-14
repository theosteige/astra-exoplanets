"""Static yield screen for untouched, direction-isolated late dwarf FFI targets.
All dates and projections are survey metadata. No flux or threshold epochs.
"""
from pathlib import Path
import gzip,hashlib,json,sys,time,csv,datetime
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
import revisit_inventory as inv
from select_stars import IDX,BASE as OLD
from scipy.special import ndtr
TOP=Path(__file__).resolve().parents[1]
HOME=TOP/'southern'
W=Path('remaining_ffi')
def hashf(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def xyz(a,d):
    a=np.deg2rad(np.asarray(a,dtype='f8'));d=np.deg2rad(np.asarray(d,dtype='f8'))
    return np.column_stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)))
def offsets(a,r,d,y):
    c,dv=a[r].to_numpy(float),a[d].to_numpy(float)
    dra=a.pmra.fillna(0.).to_numpy(float)/np.cos(np.deg2rad(dv))/3600000.*y if 'pmra' in a else 0.
    dde=a.pmdec.fillna(0.).to_numpy(float)/3600000.*y if 'pmdec' in a else 0.
    return xyz(c+dra,dv+dde)
def relative_path(p):
    if p.is_relative_to(OLD):return 'earlier_catalogue/'+str(p.relative_to(OLD))
    if p.is_relative_to(TOP):return 'project/'+str(p.relative_to(TOP))
    assert not p.is_absolute()
    return str(p)
def fields(stars,meta,checkold=True):
    inputs=[p for p in inv.sources()if p!=Path('ffi/cohort.csv')]+[
        Path(p) for p in ['outer/gaiaultra/directions.csv.gz','ttv/ffi_footprint.csv','ttv/gap/proposal.csv',
          'ttv/eclipse/guard.csv','ttv/ridge/roster.csv','outer/cheops/hosts.csv','outer/cheops/matched.csv',
          'outer/kbridge/stars.csv','outer/kbridge/eligible.csv','outer/mearth/stars.csv.gz','ffi/EXCLUSIONS.csv',
          'k2/findings/secondary/212609826/combined/detector_controls.csv']]
    inputs.extend([TOP/p for p in ['revisit/allocation.csv.gz','temper/roster.csv.gz','kepler/roster.csv.gz']])
    if checkold:
        for q in ['nearby','new_near','other_near','more_hosts','short_hosts','ps_compact']:
            inputs.append(OLD/'results'/f'{q}.csv')
        inputs.extend([OLD/'ref/nasa_toi.dat',OLD/'ref/exo_ctoi.dat',IDX/'coordinates.parquet'])
    inputs=list(dict.fromkeys(inputs))
    # Hardware and identifiers are vetoes. Propagate at three dates to bound large proper motions.
    Ys=[0,5,11]
    dirs=[offsets(stars,'ra','dec',y)for y in Ys]
    dist=np.full(len(stars),1e8)
    known=np.zeros(len(stars),bool)
    details=[]
    for p in inputs:
        if not p.is_file():raise FileNotFoundError(p)
        label=relative_path(p)
        if p.suffix=='.parquet':a=pd.read_parquet(p,columns=['tic','ra','dec']).dropna().drop_duplicates('tic')
        else:
            a=pd.read_csv(p,low_memory=False,dtype={z:'string' for z in ['gaia','Gaia','GaiaDR3','source_id','gaia_id','tic','TIC']})
        found=np.zeros(len(stars),bool)
        for col in ['gaia','Gaia','GaiaDR3','source_id','gaia_id']:
            if col in a:
                found|=stars.source_id.astype(str).isin(a[col].dropna().astype(str).str.replace(r'\.0$','',regex=True)).to_numpy()
        known|=found
        minimum=np.full(len(stars),1.e8)
        for r,d in [('ra16','dec16'),('ra','dec'),('RA','Dec')]:
            if r not in a or d not in a:continue
            b=a.dropna(subset=[r,d])
            if len(b)==0:continue
            tree=None
            for y,z in zip(Ys,dirs):
                if tree is None or 'pmra'in b:tree=cKDTree(offsets(b,r,d,y))
                minimum=np.minimum(minimum,2*np.arcsin(np.clip(tree.query(z)[0]/2,0,1))*206264.806)
        details.append(dict(file=label,sha256=hashf(p),n=len(a),same=int(found.sum()),close=int((minimum<315).sum()),sky=bool(minimum.min()<1.e8)))
        dist=np.minimum(dist,minimum)
    stars['guard']=dist
    stars['known']=known
    meta['explicit_guards']=details
    return stars
def paper_noise(d,meta):
    f=Path('ffi/frontier_proposal.json')
    beta=json.loads(f.read_bytes())['beta'];meta['beta']=beta
    m=d.tmag.to_numpy()-14;b=d.gal_b.abs().to_numpy()
    d['noise']=np.exp(np.column_stack([m*0+1,m,np.maximum(0,m)**2,(b<22),(b<12),d.nnorth/d.n,(d.dec<-50)])@np.array(beta))
    ref=np.maximum(4,d.p_venus*1.25)
    d['ref']=ref
    d['hrs']=.8*24*.0756*d.rad*(ref/d.mass)**(1/3)
    d['z1']=(.0091577/d.rad)**2*1e6/d.noise*np.sqrt(19*d.hrs/ref)
    d['d']=d.z1*np.sqrt(d.n)*2.4**2
    d['t']=d.z1*np.sqrt(d.nlate)*2.4**2
    d['floor']=np.minimum(d.d/6.9,d.t/4.2)
    return d
def survey():
    W.mkdir(exist_ok=True)
    p=Path('ffi/cohort.csv');a=pd.read_csv(p,dtype={'control':'string','source_id':'int64'})
    s=Path('ffi/sectors.csv.gz');q=pd.read_csv(s)
    meta=dict(utc=utc(),parent={str(f):hashf(f)for f in (p,s)})
    a['ecl']=np.degrees(np.arcsin(xyz(a.ra,a.dec)@xyz(270,66.56071)[0]))
    a=a[(a.control.isna())&(a.match2min>315)&(a.tmag<=15.95)&(a.teff<=3900)&(a.rad<=.51)&(a.ruwe<=1.32)&(a.ipd_frac_multi_peak<=2)].copy()
    a=a[(a.p_venus<=39)&(a.ecl.abs()>=15)&((a.ra<258)|(a.ra>308)|(a.dec<31)|(a.dec>58))]
    a=fields(a,meta)
    print(len(a),'guard cut',int((a.guard>315).sum()),'exact',a.known.sum(),flush=True)
    a=a[(~a.known)&(a.guard>315)].copy()
    a['pre55']=q[q.sec.le(55)].groupby('source_id').size().reindex(a.source_id,fill_value=0).to_numpy()
    assert (a.pre55==a.n).all()
    a['sep']=np.minimum.reduce([2*np.arcsin(cKDTree(offsets(a,'ra','dec',y)).query(offsets(a,'ra','dec',y),k=2)[0][:,1]/2)*206264.806 for y in (0,5,11)])
    a=paper_noise(a,meta).sort_values('floor',ascending=False)
    a['spheres']=a.source_id.isin(pd.read_csv('ffi2/metadata/eligible.csv.gz',usecols=['source_id']).source_id)
    a.to_csv(W/'population.csv.gz',index=False,float_format='%.14g',compression=dict(method='gzip',mtime=0))
    (W/'origins.json').write_text(json.dumps(meta,indent=1)+'\n')
    print('no directions',[(r['file'],r['n']) for r in meta['explicit_guards'] if not r['sky']])
    print(a.groupby([a.gal_b.abs()>7,a.spheres,a.nlate>1]).floor.agg(['size','mean','max',lambda q:(q>.8).sum(),lambda q:(q>1).sum()]).round(2))
if __name__=='__main__':survey()

