"""Crossmatch Gaia DR3 positions and K2 product metadata at the cluster fields."""
from pathlib import Path
import sys
import json
import gzip
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import A,D,sha
from catalog_superstamps import OUT,COORDS
from nearby_catalog import pin,sph,guard
from precision_catalog import TIMES,active_rosters


def cat(key):
    return OUT/(key+'.txt.gz')


def coordinates():
    sets={c:set(pd.read_csv(cat(f'k2sff_{c:02}'),header=None,dtype=str)[0])for c in (5,16,18)}
    x=pd.read_csv(A/'k2ticxmatch_20210831.csv.gz',dtype=str,keep_default_na=False,usecols=['epic','tid','ra','dec'])
    x=x.loc[x.epic.isin(set.union(*sets.values()))].drop_duplicates('epic').copy()
    x.ra=x.ra.astype(float);x.dec=x.dec.astype(float)
    report={}
    for c,s in sets.items():
        x['c'+str(c)]=x.epic.isin(s)
        report[c]=dict(k2sff=len(s),missing_crossmatch=len(s-set(x.epic)))
    return x,report


def match(z,y):
    d,i=cKDTree(sph(y,'ra','dec')).query(sph(z,'ra','dec'),workers=1)
    return np.rad2deg(2.*np.arcsin(d/2.))*3600.,i


def stars(x,field):
    cols='Gaia ra dec plx err pmra pmdec ruwe g color rp teff'.split()
    a=pd.read_csv(cat('gaia_'+field),sep='\t',names=cols,dtype={'Gaia':str})
    a['field']=field
    a['mg']=a.g+5.*np.log10(a.plx)-10.
    a['color_dwarf']=(a.color>=1.9)&(a.mg>=8.5)&(a.plx/a.err>=5.)&(a.ruwe<1.55)
    a['bright_dwarf']=a.color_dwarf&(a.g<17.8)&(a.color>=2.10)&(a.mg>=9.3)
    psf=pd.concat([pd.read_csv(cat('psfk2_'+q),sep=' ',names=['ra','dec']) for q in
                   (('m67-c13','m67-c14')if field=='m67'else('m44',))],ignore_index=True)
    pos=a[['ra','dec']].copy()
    pos['ra']-=16.*a.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(a.dec)))
    pos['dec']-=16.*a.pmdec.fillna(0.)/3.6e6
    # PSFK2 and EPIC astrometric epochs may differ. Try J2000 and
    # catalogued Gaia position, track both, never silently resolve duplicates.
    for key,q in [('psf',psf),('epic',x)]:
        d,i=match(pos,q);d2,i2=match(a,q)
        a[key+'_sep2000']=d;a[key+'_sep2016']=d2
        a[key+'_nearest']=np.minimum(d,d2)
        if key=='epic':
            v=q.iloc[np.where(d<=d2,i,i2)].reset_index(drop=True)
            ok=np.minimum(d,d2)<=1.65
            for name in ('epic','tid'):a[name]=np.where(ok,v[name],'')
            for c in (5,16,18):
                name='c'+str(c)
                a[name]=ok&v[name]
            a['ambiguous']=ok&((d<=1.65)&(d2<=1.65)&(i!=i2))
    a['psf5']=a.psf_nearest<=1.65
    a['discovery']=a.psf5|a.c5
    a['repeat']=a.discovery&(a.c16|a.c18)
    a['three']=a.discovery&a.c16&a.c18
    return a


def classify(root,x):
    details={}
    failed=np.zeros(len(x),bool);prior=failed.copy()
    matched=np.zeros(len(x),bool)
    def compare(name,y,cols,lim,photo):
        d,dup,bad=guard(x,y,cols,lim,TIMES)
        if photo:prior[:]|=bad
        failed[:]|=bad;matched[:]|=dup
        details[name]=dict(n=len(y),lim=lim,near_or_id=int((bad&x.color_dwarf).sum()))
    for name,f,lim,cols in active_rosters(root):
        photo=name.startswith('K2')or name=='outerK2'or name.startswith('controls')
        compare(name,pd.read_csv(f,dtype=str,keep_default_na=False,usecols=[k for k in cols if k]),cols,
                105. if photo else 300.,photo)
    for k in ('external/sample','singlefold/reservations'):
        compare(k,pd.read_csv(D/(k+'.csv'),dtype=str,keep_default_na=False),('epic','tid','Gaia','ra','dec'),105.,True)
    x['match_existing']=matched;x['k2_guard']=prior;x['any_guard']=failed
    return details


def main(root):
    x,report=coordinates()
    data=pd.concat([stars(x,key)for key in COORDS],ignore_index=True)
    data.ambiguous|=(data.epic!='')&data.epic.duplicated(False)
    guards=classify(root,data)
    out=data.loc[data.color_dwarf&(data.discovery|data.c16|data.c18)].copy()
    digest={name:sha((A/name).read_bytes())for name in ['k2ticxmatch_20210831.csv.gz']}
    stats=[]
    for name,g in data.groupby('field'):
        for cut,m in [('red',g),('dwarf',g[g.color_dwarf]),('brighter',g[g.bright_dwarf])]:
            repeated=m[m.repeat&~m.ambiguous]
            clean=repeated[~repeated.any_guard]
            row=dict(field=name,cut=cut,n=len(m),psf5=m.psf5.sum(),k2sff5=m.c5.sum(),
                     c5_any=m.discovery.sum(),c16=m.c16.sum(),c18=m.c18.sum(),
                     repeats=len(repeated),three=repeated.three.sum(),
                     outside_prior_ids=(~repeated.match_existing).sum(),outside_k2=(~repeated.k2_guard).sum(),
                     preliminary=len(clean),three_prelim=clean.three.sum(),
                     only_c5=int((m.discovery&~m.c16&~m.c18&~m.any_guard).sum()))
            stats.append(row)
    print(pd.DataFrame(stats).to_string(index=False))
    print('Crossmatch',report)
    print(out[out.repeat&~out.ambiguous&~out.any_guard].sort_values('g')[
          'epic tid Gaia field g mg color plx ruwe teff psf5 c5 c16 c18'.split()].head(20).to_string(index=False))
    print('Unassigned C5 candidates',len(out[out.discovery&~out.ambiguous&~out.any_guard&out.bright_dwarf]))
    meta=dict(crossmatch=report,source=digest,guards=guards)
    for name,df in [('clusters',out),('counts',pd.DataFrame(stats))]:
        pin(OUT/(name+'.csv'),df.to_csv(index=False,float_format='%.12g',lineterminator='\n').encode())
    pin(OUT/'checks.json',(json.dumps(meta,indent=2)+'\n').encode())


if __name__=='__main__':main(Path(sys.argv[1]))
