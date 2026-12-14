"""Stellar sensitivity and identity checks for the direct-repeat and imaged cohorts."""
import gzip,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from host_inventory import DEST,store,apply_masks,geometry,pin,table,sha,guard,TIMES
from nearby_catalog import prior_hits
from rank_k2 import bounds
from acquire import A

K=['epic','tid','Gaia','ra','dec']


def tics():
    parts=[]
    for p in sorted(DEST.glob('tic_*.json.gz')):
        x=json.loads(p.with_suffix('.receipt').read_bytes())
        b=gzip.decompress(p.read_bytes());assert sha(b)==x['sha256']
        for r in json.loads(b)['data']:
            r.update(tid=str(r['ID']),Gaia=str(r['GAIA']or''),pmra=r['pmRA'],pmdec=r['pmDEC'])
            parts.append(r)
    z=pd.DataFrame(parts)
    assert len(z)==10849 and z.tid.is_unique
    return z


def create():
    main=pd.read_csv(DEST/'census.csv.gz',dtype={'epic':str,'tid':str,'Gaia':str})
    direct=pd.read_csv(DEST/'c19_index.csv.gz',dtype={'epic':str,'tid':str})
    imaged=main[main.possible].copy()
    x=direct[direct.usable_metadata].copy()
    provisional=imaged[['epic','tid','ra','dec']].copy()
    supers=x[['epic','tid','ra','dec']].copy()
    z=pd.concat([provisional,supers]).drop_duplicates('epic')
    assert z.tid.is_unique
    z=z.rename(columns={'ra':'xra','dec':'xdec'}).merge(tics(),on='tid',how='left',validate='one_to_one')
    z=z.merge(main[['epic','clocks','hostname','confirmed','imaged','camps','kp','periods']],
              on='epic',how='left',validate='one_to_one')
    z=z.merge(x[['epic','train']],on='epic',how='left',validate='one_to_one')
    z['cohort']=np.where(z.train.notna(),'C19','hosts')
    z['imaged']=z.imaged.fillna('');z['clocks']=z.clocks.fillna(0).astype(int)
    z['campaigns']=z.camps.fillna('').astype(str).str.replace(r'\.0$','',regex=True)
    z.loc[z.train.notna(),'campaigns']=z.train.dropna().astype(int).astype(str)+' 19'
    q=pd.read_csv(A/'nasa_k2.csv',usecols=['epic_number','k2_kepmag','tm_name'],dtype={'epic_number':str})
    q=q.drop_duplicates('epic_number').set_index('epic_number')
    z.kp=z.kp.fillna(z.epic.map(q.k2_kepmag))
    z['tm_name']=z.epic.map(q.tm_name)
    z['sep_pm']=np.minimum.reduce([np.hypot((z.xra-z.ra)*3600.*np.cos(np.deg2rad(z.dec))-dt*z.pmra.fillna(0)/1.e3,
                                   (z.xdec-z.dec)*3600.-dt*z.pmdec.fillna(0)/1.e3)for dt in TIMES])
    z['different_ir']=[bool(isinstance(k,str)and k and isinstance(tm,str)and k not in tm)for k,tm in zip(z.TWOMASS,z.tm_name)]
    z['id_risk']=z.disposition.notna()|z.duplicate_id.notna()|(z.sep_pm>=2.5)|z.different_ir
    z['r']=z.rad;z['m']=z.mass;z['t']=z.Teff;z['L']=z.lum
    z['absolute_k']=z.Kmag+5.*np.log10(z.plx.where(z.plx>0)/100.)
    mk=z.absolute_k
    z['mann_r']=1.9515-.3520*mk+.0168*mk**2
    z['mann_m']=10.**sum(a*(mk-7.5)**i for i,a in enumerate([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]))
    k=mk.between(4.5,10.)&(z.e_plx<.12*z.plx)
    for key in ('r','m'):
        z.loc[k&z[key].isna(),key]=z.loc[k&z[key].isna(),'mann_'+key]
    z['color']=z.gaiabp-z.gaiarp
    z['L']=z.L.fillna(z.r**2*(z.t/5772.)**4)
    ok=z.r.between(.073,.85)&z.m.between(.065,.92)&z.t.between(2450.,4800.)&z.L.between(.0001,.5)&z.kp.between(7.,18.2)
    z['stellar']=ok
    for i,name in enumerate(['prv','prg','pmg','pem']):
        z[name]=np.nan
        z.loc[ok,name]=[365.256*(l/bounds(t)[i])**.75/m**.5 for l,m,t in zip(z[ok].L,z[ok].m,z[ok].t)]
    z['hz_hours']=1.815*z.r*(z.prg/z.m)**(1./3.)
    z['earth_ppm']=1e6/(z.r*109.076)**2
    z['sigma']=np.hypot(95.,125.*10.**(.24*(z.kp-12.)))
    z['snr1']=z.earth_ppm/z.sigma*np.sqrt((z.hz_hours/.49)*70./z.prg)
    z['eligible']=ok&~z.id_risk&(z.contratio.fillna(0.)<.60)&(z.prv<105.)&~z.lumclass.eq('GIANT')
    print('Stellar shortlist',z.groupby(['cohort'])[['stellar','eligible','id_risk']].sum(),flush=True)
    print(z[z.eligible].groupby(['cohort',z.prv<45.]).size(),flush=True)
    return z


def run(pre,root,commit=False):
    z=create()
    k=['epic','tid','Gaia','tm_name','ra','dec','pmra','pmdec','xra','xdec','cohort','clocks',
       'hostname','imaged','campaigns','periods','kp','Tmag','color','r','m','t','L','plx','e_plx',
       'contratio','absolute_k','mann_r','mann_m','sep_pm','different_ir','id_risk','stellar','eligible',
       'prv','prg','pmg','pem','hz_hours','earth_ppm','sigma','snr1']
    y=z[k].copy()
    x=y[y.eligible].reset_index(drop=True)
    x,checks,curr,spec=apply_masks(pre,root,x)
    ng=root/'ttv/ngts/roster.csv'
    y0=table(ng)
    sep,dup,veto=guard(x,y0.copy(),(None,'tic','source_id','ra','dec'),315.,TIMES)
    x['ngts']=veto;x['overlap']|=veto
    checks['NGTS_final']=veto;checks['NGTS_final_arcsec']=sep;checks['NGTS_final_duplicate']=dup
    spec['NGTS_final']=dict(n=len(y0),limit=315.,blocked=int(veto.sum()),sha256=sha(ng.read_bytes()))
    x['prior'],spec['references']=prior_hits(x,pre/'ref',root/'refs')
    pos=geometry(x)
    x['footprints']=x.epic.map(pos.groupby('epic').sector.nunique()).fillna(0).astype(int)
    x['nominal_return']=np.where(x.cohort=='C19',np.minimum(1.,7.23/x.prg),np.minimum(1.,24.*x.footprints/x.prg))
    x['disjoint']=~x.overlap
    print(x.groupby(['cohort','overlap']).size(),flush=True)
    print(x[x.disjoint].groupby(['cohort',x.prv<45.]).size(),flush=True)
    for tag,a in x[x.disjoint].groupby('cohort'):
        order=a.sort_values('snr1',ascending=False)
        print(order[['epic','tid','hostname','imaged','campaigns','footprints','two_min','kp','Tmag','r','t','prv','snr1','prior']].round(3).head(18).to_string(index=False),flush=True)
    if commit:
        for name,obj in [('stellar',y),('assessed',x),('refreshed_masks',checks),('footprints',pos)]:
            store(name,obj)
        pin(DEST/'refined.json',(json.dumps(spec,indent=2)+'\n').encode())
    else:x.to_csv('tmp/host_assessed.csv',index=False)


if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--save'in sys.argv)
