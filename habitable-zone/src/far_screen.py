"""Power and contamination screen for TESS two-minute fields outside the GCNS experiment.
No new light curve, TCE epoch or RV data are read. Train only on discovery CDPP.
"""
from pathlib import Path
import json,gzip,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from far_catalog import ROOT,WORK,IDX,sample,dig
import yield_ffi as y
import footprint as fp
import revisit_inventory as rv
import stellar_screen as st
from select_stars import BASE
def train():
    files=sorted(Path('survey/receipts').glob('discovery_*.jsonl.gz'))
    data=[]
    for f in files:
        with gzip.open(f,'rt')as src:
            for line in src:
                q=json.loads(line)
                if q['typ']!='spoc':continue
                for row in q['m']:
                    data.append([q['tic'],row['TESSMAG'],row['CDPP1_0'],row['CROWDSAP'],row['SECTOR']])
    a=pd.DataFrame(data,columns=['tic','t','cdpp','crowd','sector'])
    a=a[a.t.between(10,16.5)&a.cdpp.between(80,30000)&a.crowd.between(.9,1.02)].copy()
    assert not a.duplicated(['tic','sector']).any()
    a=a.groupby('tic').median()
    t=a.t.to_numpy()
    def u(t):return np.column_stack([1+t*0,t-13,np.maximum(0.,t-13)**2])
    A=u(t);sig=np.log(a.cdpp.to_numpy())
    use=(a.index.to_numpy()%3!=0)
    beta=least_squares(lambda b:A[use]@b-sig[use],[7.1,.53,.02],loss='soft_l1',f_scale=.15).x
    err=sig-A@beta
    tests=[]
    for i in range(10,17):
        val=~use&(t>=i)&(t<i+1)
        if val.any():tests.append(dict(mag=i,n=int(sum(val)),p16_p50_p84=np.exp(np.quantile(err[val],[.16,.50,.84])).tolist(),cdpp=float(np.median(a.cdpp[val]))))
    log=dict(files={str(p):dig(p)for p in files},stars=len(a),train=int(use.sum()),coef=beta.tolist(),validation=tests)
    return lambda mag:np.exp(u(mag)@beta),log
def build(n):
    x=pd.read_parquet(WORK/f'tic{n}.parquet')
    assert np.array_equal(x.tic,sample(n).tic)
    x=x[~x.GAIA.isna()&x.disposition.isna()&(x.wdflag.fillna(0)==0)].copy()
    x['mk']=x.Kmag-10+5*np.log10(x.plx.where(x.plx>0))
    x['color']=x.gaiabp-x.gaiarp
    # Empirical scale inside the calibrators' approximate range. The alternative
    # TIC branch keeps cool stars without trustworthy parallaxes in the inventory.
    good=x.mk.between(4.6,9.97)&(x.plx/x.e_plx>7)&(x.e_Kmag<.13)&x.color.between(1.52,5.25)
    x['rad_tic']=x.rad;x['mass_tic']=x.mass
    x['rad']=np.where(good,st.radii(x.mk.clip(4,11)),x.rad)
    x['mass']=np.where(good,st.masses(x.mk.clip(4,11)),x.mass)
    x['basis']=np.where(good,'mk','tic')
    x['ts']=np.where(x.Teff.between(2500,4500),x.Teff,np.interp(x.color,[1.5,1.7,2,2.5,3,3.5,4.5,5.2],[4110,3940,3690,3425,3200,3030,2730,2550]))
    x=x[x.rad.between(.08,.57)&x.mass.between(.065,.655)&x.ts.between(2550,4000)&x.Tmag.between(9.8,16.45)].copy()
    x['source_id']=x.GAIA.astype(str)
    x['ra16']=(x.ra+x.pmRA.fillna(0)*16./3.6e6/np.cos(np.deg2rad(x.dec)))%360
    x['dec16']=x.dec+x.pmDEC.fillna(0)*16./3.6e6
    x=x.rename(columns={'Tmag':'tmag','pmRA':'pmra','pmDEC':'pmdec','TWOMASS':'tm','GAIA':'sid','KIC':'kic','known':'catalogued'})
    x['lum']=x.rad**2*(x.ts/5772)**4
    for key,s in zip(['prv','prg','pmg','pem'],st.hz_bound(x.ts.to_numpy())):
        x[key]=365.256*(x.lum/s)**.75/np.sqrt(x.mass)
    x['d1']=1.e6/(109.076*x.rad)**2
    x['td']=24*.07562*x.rad*(x.prg/x.mass)**(1/3)
    return x
def guard(x,info):
    x=y.fields(x,info,checkold=False)
    # Add complete direction vetoes. Previous TESS tables use TIC
    # identifiers, so the full (all 2-min targets) table is not itself a guard.
    old=rv.mdirs(BASE)
    g=pd.read_parquet(IDX/'coordinates.parquet',columns=['tic','ra','dec']).drop_duplicates('tic')
    prev=pd.read_csv(BASE/'results/search_cohorts.csv',usecols=['tic'])
    q=g[g.tic.isin(set(old.tic)|set(prev.tic))]
    files=[Path('ffi/cohort.csv'),Path('k2/archive/k2ticxmatch_20210831.csv.gz'),
       Path('k2/tmp/deep/clear.csv'),y.TOP/'frontier/stars.csv.gz',
       Path('k2/design/host_inventory/c19_supplement.csv.gz')]
    for f in ['nearby','new_near','other_near','more_hosts','short_hosts','ps_compact']:
        files.append(BASE/'results'/f'{f}.csv')
    details=[]
    for p in [None,*files]:
        a=q if p is None else pd.read_csv(p,low_memory=False,dtype={k:'string'for k in ('tic','TIC','tid')})
        same=np.zeros(len(x),bool)
        for k in ('tic','TIC','tid'):
            if k in a:same|=x.tic.isin(pd.to_numeric(a[k],errors='coerce')).to_numpy()
        sep=np.full(len(x),1.e8)
        for r,d in [('ra16','dec16'),('ra','dec'),('RA','Dec')]:
            if r not in a or d not in a:continue
            b=a.dropna(subset=[r,d])
            if not len(b):continue
            for yr in [0.,5.,11.]:
                t=cKDTree(y.offsets(b,r,d,yr))
                sep=np.minimum(sep,2*np.arcsin(np.clip(t.query(y.offsets(x,'ra16','dec16',yr))[0]/2,0,1))*206264.806)
            break
        x['known']|=same
        x['guard']=np.minimum(x.guard,sep)
        details.append(dict(source=y.relative_path(p)if p else'previous_2min_pixels',hash=dig(p)if p else dig(IDX/'coordinates.parquet'),n=len(a),matched=int(same.sum()),near=int((sep<315).sum())))
    info['extra_guards']=details
    return x
def screen(n):
    predict,info=train()
    x=build(n)
    print('base',len(x),x.catalogued.sum(),'noise',info['coef'],info['validation'][-2],flush=True)
    x=guard(x,info)
    x['sig']=predict(x.tmag)/np.maximum(.3,1.-x.contratio.fillna(.1).clip(.0,.7))
    x.to_parquet(WORK/f'check{n}.parquet',index=False)
    x=x[~x.known&(x.guard>315)].copy().sort_values('sig').drop_duplicates('source_id')
    print('protected clear',len(x),x.transit_hosts.sum(),'rad<.31',sum(x.rad<.31),flush=True)
    parts=pd.concat([pd.read_parquet(p,columns=['tic','sector','file'])for p in sorted(IDX.glob('s????.parquet'))])
    short=parts[parts.tic.isin(x.tic)]
    assert short.sector.max()<=109 and not short.duplicated(['tic','sector']).any()
    geom=fp.project(x,last=111)
    geom=geom.sort_values('edge',ascending=False).drop_duplicates(['tic','sector'])
    v=geom.merge(short,on=['tic','sector'],how='outer',validate='one_to_one')
    assert v.file.notna().sum()==x.n.sum()
    v=v[(v.edge>8)|v.file.notna()].copy()
    v['two']=v.file.notna()
    v['info']=np.where(v.two,1.,np.where(v.sector<27,.55,.76))
    x['nv']=x.tic.map(v.groupby('tic').size())
    x['neff']=x.tic.map(v.groupby('tic')['info'].sum())
    x['z1']=x.d1/x.sig*np.sqrt(x.neff*19.0/x.prg*.80*x.td)
    x['z1_short']=x.z1*np.sqrt(x.n/x.neff)
    x['r10']=np.sqrt(10./x.z1)
    info['n']=len(x);info['visits']=len(v);info['n_short']=int(x.n.sum())
    print(x.z1.describe(percentiles=[.90,.97,.99]).round(3))
    for r in [1.,1.6,2.,2.5]:
        z=x.z1*r*r
        print('size',r,'z>10,7',sum(z>10),sum(z>7),'geometric opportunities',round((.00465047*x.rad/((x.prg/365.256)**(2./3)*x.mass**(1./3))*(z>10)).sum(),2))
    x.sort_values('z1',ascending=False).to_parquet(WORK/f'power{n}.parquet',index=False)
    v.sort_values(['tic','sector']).to_parquet(WORK/f'visits{n}.parquet',index=False)
    (WORK/f'screen{n}.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':screen(int(sys.argv[1]))
