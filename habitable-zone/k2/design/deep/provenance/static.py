"""Prior exposure summaries only. No times selected by individual transit scores."""
from pathlib import Path
import csv,json,gzip,re,math,sys
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from rank_k2 import stellar,priors,bounds
from acquire import sample,sha
from singlefold_catalog import visits
from nearby_catalog import sph
from serendip_power import DATES
base=Path('tmp/deep')
def source():
    d=sample();s=stellar()
    prior=pd.read_csv('design/inputs.csv',dtype=str).set_index(['epic','code'])
    rows=[]
    used={f:set(pd.read_csv('design/'+f+'/sample.csv').epic)for f in ('coherent','singlefold','drift','reseed','everest2','everest','serendip','fill','triplet','relay','imaged')}
    fcor=pd.concat([pd.read_csv('findings/'+f+'/inventory.csv')for f in ('coherent','singlefold')])
    fc=fcor.groupby('epic').sigma_fcor.median().to_dict()
    noise=pd.read_csv('design/serendip/noise.csv')
    flagged=set(pd.read_csv('design/history.csv').epic)
    extra=set().union(*(used[f]for f in ('serendip','fill','triplet','relay','imaged')))
    retired={211756629,211840179,211693763,211716629,211904757,211705744,212072539,212154564,211718187,211410771,211423671,211908826,211934092,212563850,212563954,212621588,212609826,211642289,212456147,211407372,212744106,211958142,212513299,248722431}
    for e,p in d.items():
        if p.known=='True'or e in flagged or p.control or not p.test or p.test[0]not in (16,17,18)or not set(p.train).issubset([5,6,18]):continue
        if e in extra|retired:continue
        t=s.get(e,{})
        if not t:continue
        src=priors(p,t);R=src['radius'];M=src['m'];T=src['teff'];L=src['L']
        if not (.08<R<.52 and .07<M<.6 and 2600<=T<3900 and L>0.):continue
        hz=[365.256*(L/v)**.75/M**.5 for v in bounds(T)]
        if hz[0]>33.:continue
        flux=float(t.get('contratio')or .3)
        G=float(t.get('GAIAmag')or p.mag)
        color=float(t.get('gaiabp')or 0.)-float(t.get('gaiarp')or 0.)
        sn=np.exp(np.interp(G,noise.g,np.log(noise['median'])))
        ss=np.exp(np.interp(G,noise.g,np.log(noise.sff)))
        SF=Path('tmp/results')/(str(e)+'.json.gz')
        if not SF.is_file():continue
        b=SF.read_bytes()
        out=json.loads(gzip.decompress(b))
        assert out['epic']==e
        st=out['visits']
        if not(len(st)==len(p.train)and all(k['n']>=1500 for k in st)):continue
        for r in st:
            assert r['camp']in p.train
            z=prior.loc[str(e),str(r['camp'])]
            assert int(z.rows_withheld)==0 and r['sha256']in (z.sha256,z.raw_sha256_if_different)
        S=np.median([k['sig']for k in st])
        EV=e in (used['everest2']|used['everest'])
        pool=('dense'if e in used['singlefold']else 'join'if e in used['coherent']else'EV_remnant'if EV else'SFF_only')
        group='repeat'if e in (used['drift']|used['reseed'])else pool
        b0=t.get('GAIA')or p.Gaia
        flags=src['flags']
        if b0!=p.Gaia and p.Gaia:flags+=' discordant'
        if t.get('TWOMASS')and t['TWOMASS']not in p.tm_name:flags+=' tm'
        star=dict(epic=e,tid=p.tid,Gaia=b0,tm_name=p.tm_name,ra=t['ra'],dec=t['dec'],pmra=t['pmRA']or 0.,pmdec=t['pmDEC']or 0.,train=' '.join(map(str,p.train)),test=p.test[0],r=R,mass=M,t=T,L=L,prv=hz[0],prg=hz[1],pmg=hz[2],pem=hz[3],source=src['stellar'],flags=flags.strip(),G=G,C=color,Tmag=t.get('Tmag'),plx=t.get('plx'),eplx=t.get('e_plx'),Kmag=t.get('Kmag'),blend=flux,S=S,median_sff=ss,median_fcor=sn,actual_fcor=fc.get(e,np.nan),pool=pool,group=group,has_ev=EV,source_sha=sha(b))
        rows.append(star)
    a=pd.DataFrame(rows)
    for col in ('ra','dec','pmra','pmdec','Tmag','plx','eplx','Kmag'):a[col]=pd.to_numeric(a[col],errors='coerce')
    a.to_csv(base/'primary.csv',index=False)
    print(a.shape)
if __name__=='__main__':source()
