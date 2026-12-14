"""Metadata-only exclusions for the independent FFI survey. Use no new light curves."""
from pathlib import Path
import json,sys,os,hashlib,csv,datetime
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
F=Path('../ffi')
OLD=Path(os.environ.get('OLD','/Users/theosteiger/.t3/scratch/2026-12-13-i-am-inspired-by-this-5b56e45e/exoplanet'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p):return json.loads(Path(p).read_text())
def xyz(r,d):
    r,d=np.radians(r),np.radians(d)
    return np.column_stack((np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)))
def moved(df,yr):
    return xyz(df.ra.to_numpy()+yr*df.pmra.fillna(0).to_numpy()/3.6e6/np.cos(np.radians(df.dec.to_numpy())),df.dec.to_numpy()+yr*df.pmdec.fillna(0).to_numpy()/3.6e6)
def model(frame):
    beta=np.array(read(F/'frontier_proposal.json')['beta'])
    m=frame.tmag.to_numpy()-14
    b=np.abs(frame.gal_b.to_numpy())
    return np.exp(np.column_stack([m*0+1,m,np.clip(m,0,None)**2,(b<22),(b<12),frame.nnorth.to_numpy()/frame.n.to_numpy(),(frame.dec.to_numpy()<-50)])@beta)
def survey():
    stars=pd.read_csv(F/'cohort.csv',dtype={'source_id':'int64','control':'string'})
    stars['seq']=stars.index
    stars['ecl']=np.degrees(np.arcsin(moved(stars,0)@xyz(270,66.56071)[0]))
    sec=pd.read_csv(F/'sectors.csv.gz')
    files=[F/f'{s}_inventory.csv' for s in ['training','supplement','continuation','frontier']]
    prev=set(int(r['source_id'])for f in files for r in csv.DictReader(open(f)))
    assert len(prev)==3680 and prev=={int(p.stem)for p in (F/'train').glob('*.json')}
    old=stars[stars.source_id.isin(prev)]
    neighbours={int(p.name.split('.')[1])for p in (F/'neighbors').glob('*.*.json')if p.name.split('.')[1].isdigit()}
    avoid=prev|neighbours
    meta={str(f):dict(sha256=sha(f))for f in files+[F/'cohort.csv',F/'sectors.csv.gz',F/'frontier_proposal.json']}
    arrays={'coordinated':[],'other':[],'ours':[moved(old,yr) for yr in (0,5,11)]}
    def add(p,key='coordinated',r='ra',d='dec',g=None):
        p=Path(p)
        data=pd.DataFrame(read(p))if p.suffix=='.json'else pd.read_csv(p,usecols=[r,d]+([g]if g else[]),dtype={g:'string'}if g else{})
        if g:avoid.update(int(s)for s in data[g].dropna()if str(s).isdigit())
        valid=data.dropna(subset=[r,d]);v=xyz(valid[r].to_numpy(dtype='f8'),valid[d].to_numpy(dtype='f8'))
        assert np.isfinite(v).all()
        meta[str(p)]=dict(n=len(v),sha256=sha(p),guard=key)
        arrays[key].append(v)
    add('../survey/hybrid/stars.csv.gz',r='ra16',d='dec16',g='source_id')
    add('../astra-exoplanets/habitable-zone/kepler/roster.csv.gz')
    add('../outer/target_list.csv')
    for n in ['stars','eligible']:add(f'../outer/kbridge/{n}.csv',g='gaia')
    for n in ['hosts','matched']:add(f'../outer/cheops/{n}.csv')
    for n in ['','external/','blocked/']:add(f'../k2/design/{n}sample.csv',g='Gaia')
    add('../astra-exoplanets/habitable-zone/reports/epic212609826/fields.json')
    add('../k2/findings/secondary/212609826/combined/detector_controls.csv')
    add(F/'EXCLUSIONS.csv',g='source_id');add(F/'field_supplement.csv')
    arrays['coordinated'].append(xyz([350.40604,130.026779],[17.29039,19.092878]))
    for n in ['nearby','new_near','other_near','more_hosts','short_hosts','ps_compact']:add(OLD/'results'/f'{n}.csv','other',g='source_id'if'near'in n else None)
    add(OLD/'ref/nasa_toi.dat','other');add(OLD/'ref/exo_ctoi.dat','other',r='RA',d='Dec')
    f=OLD/'data/index/coordinates.parquet'
    data=pd.read_parquet(f,columns=['ra','dec','tic']).dropna().drop_duplicates('tic')
    arrays['other'].append(xyz(data.ra.to_numpy(),data.dec.to_numpy()))
    meta[str(f)]=dict(n=len(data),sha256=sha(f))
    new=stars[~stars.source_id.isin(avoid)&(stars.control.isna())&(stars.ecl.abs()>=15)&(stars.n>=2)&(stars.nlate>=2)&(stars.rad<=.47)&(stars.tmag<=15.95)&(stars.teff<=3900)&(stars.p_venus<=26)].copy()
    print('prior stars',len(old),'neighbour ids',len(neighbours),'pre geometry',len(new))
    for key,cloud in arrays.items():
        points=np.concatenate(cloud);tree=cKDTree(points)
        new[key]=np.minimum.reduce([2*np.arcsin(tree.query(moved(new,y))[0]/2)*206264.806 for y in (0,5,11)])
        print(key,len(points),'clear 315,510,980,1240',*(int((new[key]>q).sum())for q in [315,510,980,1240]))
    new['nearest']=new[['coordinated','other','ours']].min(axis=1)
    new=new[new.nearest>315].copy()
    for low,high,key in [(1,26,'n13'),(27,55,'n10'),(56,69,'n56'),(70,82,'n70'),(83,96,'n83'),(97,110,'n97')]:
        new[key]=sec[sec.sec.between(low,high)].groupby('source_id').size().reindex(new.source_id,fill_value=0).to_numpy()
    assert np.all(new.n13+new.n10==new.n) and np.all(new.n56+new.n70+new.n83+new.n97==new.nlate)
    new['noise']=model(new)
    period=np.maximum(new.p_venus*1.25,4.0)
    dur=.8*24*.0756*new.rad*(period/new.mass)**(1/3)
    new['zs']=(.0091577/new.rad)**2*1e6/new.noise*np.sqrt(19*dur/period)
    new['d']=new.zs*np.sqrt(new.n)*2.4**2
    new['t']=new.zs*np.sqrt(new.nlate)*2.4**2
    for k,v in [('all',new),('active guard',new[new.coordinated>1050]),('all guard',new[new.nearest>1050])]:
        y=v[(v.gal_b.abs()>10)&(v.ruwe<1.22)&(v.ipd_frac_multi_peak<=1)]
        print(k,'n',len(v),'filtered',len(y),'discovery, later sectors',y.n.sum(),y.nlate.sum(),'S97+',sum(y.n97>0))
        for threshold in [3.,3.75,4.5,5.,5.5,6.]:
            g=y[(y.d>=threshold)&(y.t>=threshold*.78)&(y.n>=3)&(y.nlate>=3)]
            print('>=',threshold,'eligible',len(g),'cost',g.n.sum(),'n97',sum(g.n97>0),'nlate>=4',sum(g.nlate>=4),'S83+',sum((g.n83+g.n97)>=2))
    new.to_csv('metadata/eligible.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    meta['metadata/eligible.csv.gz']=dict(sha256=sha('metadata/eligible.csv.gz'))
    out=dict(created=utc(),prior=sorted(prev),neighbours=sorted(neighbours),cuts='>315 arcsec for all guards at 2016, 2021, 2027. Additional TARS guards are applied in the final selection.',lp462_27=[350.40604,17.29039],k2_146=[130.026779,19.092878],inputs=meta)
    Path('metadata/geometry.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':survey()
