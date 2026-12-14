"""Static DR3 and VSX checks in a conservative discovery neighborhood."""
from compacts_headers import sha,keep,blob
from block19_catalog import emit
import gzip
import numpy as np,pandas as pd
from pathlib import Path
P=Path("tmp/interlock")
import sys,json
from scipy.spatial import cKDTree
def sky(a,b):
    a=np.deg2rad(a);b=np.deg2rad(b)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)
def positions(a,b,pa,pb,dt):
    return sky(a+dt*pa/3.6e6/np.cos(np.deg2rad(b)),b+dt*pb/3.6e6)
def sep(x,y):
    return np.rad2deg(2*np.arcsin(np.clip(.5*np.linalg.norm(np.asarray(x)-np.asarray(y),axis=-1),0,1)))*3600
def raw(field,tag,epic):
    p=field/f'{tag}_{epic}.tsv.gz'
    repair=field/'recovered'/p.name
    if repair.exists():p=repair
    data=gzip.decompress(p.read_bytes())
    hdr=json.loads(p.with_suffix('.json').read_bytes())
    assert sha(data)==hdr['sha256'] and hdr['params']['-c.rs']=='430'
    assert hdr['params']['-source']==('B/vsx/vsx' if tag=='vsx'else'I/355/gaiadr3')
    assert b'QUERY_STATUS=ERROR'not in data and b'#ERROR'not in data and b'#RESOURCE'in data
    columns=hdr['params']['-out'].split(',')
    r=[l for l in data.decode('utf-8-sig').splitlines()if l and not l.startswith('#')]
    if not r:
        assert tag=='vsx'
        return pd.DataFrame(columns=columns)
    assert r[0].strip().split('\t')==columns and r[2].startswith('-')and len(r)<6003
    return pd.DataFrame([list(map(str.strip,l.split('\t')))for l in r[3:]],columns=columns)
def one(r,m,field_path,fix,changes):
    g=raw(field_path,'gaia',r.epic);v=raw(field_path,'vsx',r.epic)
    for k in g.columns:
        if k not in ('Source','VarFlag'):g[k]=pd.to_numeric(g[k],errors='coerce')
    for k in ('RAJ2000','DEJ2000','max','min'):v[k]=pd.to_numeric(v[k],errors='coerce')
    assert g.Source.is_unique
    gaia=sky(g.RA_ICRS,g.DE_ICRS);ref=sky(r.ra16,r.dec16)
    g['sep']=sep(gaia,ref)
    g=g.sort_values('sep').reset_index(drop=True)
    target=g.iloc[0];n=g.iloc[1:].copy()
    shift=max(abs(target.pmRA-r.pmra),abs(target.pmDE-r.pmdec))
    ident=(target.Source==r.Gaia and target.sep<.4 and abs(target.Gmag-r.G)<.3 and shift<10.)
    astrom=(target.RUWE<=1.4 and target.IPDfmp<=3 and target.NSS==0 and target.Plx>0 and target.e_Plx<.1*target.Plx)
    nd=[];vd=[]
    for yr in (2014.,2015.,2016.,2019.):
        t=positions(target.RA_ICRS,target.DE_ICRS,target.pmRA,target.pmDE,yr-2016.)
        nd.append(sep(positions(n.RA_ICRS,n.DE_ICRS,n.pmRA.fillna(0.),n.pmDE.fillna(0.),yr-2016.),t))
    n['dmin']=np.min(nd,axis=0)
    n['dg']=n.Gmag-target.Gmag
    n['frac']=10.**(-.4*n.dg)
    flux=lambda d:float(n.loc[n.dmin<d,'frac'].sum())
    field=(n.dmin.min()>5. and flux(13.)<.09 and flux(24.)<1. and flux(36.)<8. and not n.loc[n.dmin<24.,'Gmag'].isna().any())
    n['identified']=n.VarFlag.eq('VARIABLE')
    if len(v):
        skyv=sky(v.RAJ2000,v.DEJ2000)
        y=positions(g.RA_ICRS,g.DE_ICRS,g.pmRA.fillna(0.),g.pmDE.fillna(0.),-16.)
        v['d16']=sep(skyv,ref)
        v['d00']=sep(skyv,positions(r.ra16,r.dec16,r.pmra,r.pmdec,-16.))
        v['dmin']=v[['d16','d00']].min(axis=1)
        ds=np.minimum(sep(skyv[:,None,:],y[None,:,:]),sep(skyv[:,None,:],sky(g.RA_ICRS,g.DE_ICRS)[None,:,:]))
        nearest=ds.min(axis=1);matched=ds.argmin(axis=1)
        v['gaia_d']=nearest;v['other']=matched
        v['gmag']=np.where(nearest<3.,g.Gmag.values[matched],np.nan)
        v['self']=(v.dmin<3.)&((v.other==0)|(v.gaia_d>=3.))
        v['bmag']=v[['gmag','max','min']].min(axis=1)
        # Both VSX columns may denote amplitudes. Only relax the conservative
        # brightness bound for an isolated, uniquely Gaia-matched VSX source
        # whose min is 5 mag brighter than both concordant G and max.
        test=(nearest<3.)&((ds<3.).sum(axis=1)==1)&v.gmag.notna()&v['max'].notna()&v['min'].notna()&(abs(v.gmag-v['max'])<=3.)&(v['min']+5.<v[['gmag','max']].min(axis=1))
        if fix:
            v.loc[test,'bmag']=v.loc[test,['gmag','max']].min(axis=1)
            changes.extend(dict(epic=r.epic,source=z['Name'],g=z['gmag'],maximum=z['max'],reported_min=z['min'],distance=z['dmin'],sep=z['gaia_d'],used=z['bmag'],kind=z['Type'])for z in v[test].to_dict('records'))

        v['source']=v['other'].map(g.Source).where(nearest<3.,'')
        moved=set(v.loc[(nearest<3.)&(matched!=0),'source'])
        n['identified']|=n.Source.isin(moved)
        q=v[~v.self].copy();q['dg']=q.bmag-target.Gmag
        j=v[v.self]
        own='|'.join(j.Type)
        eb=j.Type.str.contains('^E(?:[ABW]|$)|ECL|ELL',regex=True).any()
    else:
        q=pd.DataFrame(columns=['dmin','bmag','dg']);own='';eb=False
    def close_variable(z):
        return (z.dmin<40.)|((z.dmin<90.)&z.dg.fillna(-12.).lt(3.))|((z.dmin<210.)&z.dg.fillna(-12.).lt(-1.))|z.dg.fillna(-12.).lt(-3.)
    vars=n[n.identified].copy()
    var_n=close_variable(vars)
    var_v=close_variable(q)
    bright=(n.Gmag.lt(8.)|((n.dmin<160.)&n.Gmag.lt(11.))|((n.dmin<65.)&n.Gmag.lt(12.5)))
    peers=[]
    for i in m.itertuples():
        if i.epic==r.epic:continue
        d=sep(sky(i.ra16,i.dec16),ref)
        if d>425.:continue
        near=sep(sky(i.ra16,i.dec16),sky(n.RA_ICRS,n.DE_ICRS))
        if min(near)>1.:peers.append('unmatched');continue
        z=n.iloc[near.argmin()]
        if z.identified and z.dg<.5:peers.append('bright_variable')
    mixed=not (var_n.any()or var_v.any()or bright.any()or peers)
    out=dict(epic=r.epic,gaia3=target.Source,matched=ident,quality=astrom,field=field,mixed=mixed,
       sep=target.sep,pm_delta=shift,G=target.Gmag,ruwe=target.RUWE,ipdfmp=target.IPDfmp,nss=target.NSS,
       variable=target.VarFlag,types=own,EB=eb,plx=target.Plx,eplx=target.e_Plx,sources=len(n),vflag=len(vars),
       vsx=len(q),dg_min=n.dg.min(),nearest=n.dmin.min(),flux8=flux(8),flux13=flux(13),flux24=flux(24),flux36=flux(36),
       nearest_bright=n[n.dg<2.].dmin.min(),brightest=n.Gmag.min(),var_v=int(var_v.sum()),var_g=int(var_n.sum()),
       bright=int(bright.sum()),peer_flag=' '.join(peers),clear=ident and astrom and field and mixed and not eb)
    return out
def review(run,path,partial=False):
    dt={'epic':str,'tid':str,'center':str,'Gaia':str}
    if run=='compacts':
        q=pd.read_csv(path.parent/'footprints/members.csv',dtype=dt)
        q=q[q.group_clear];past=pd.read_csv(path/'field.csv.gz',dtype=dt).set_index('epic')
    elif run=='twovisit':
        q=pd.read_csv(path/'accepted.csv.gz',dtype=dt)
        past=pd.read_csv(path/'field11.csv.gz',dtype=dt).set_index('epic')
    else:
        p=path/'accepted.csv'
        if p.exists():q=pd.read_csv(p,dtype=dt)
        else:q=pd.read_csv(path/'accepted.csv.gz',dtype=dt)
        past=None
    changes=[];ratings=[];missing=[]
    for r in q[q.primary].itertuples():
        members=q[q.center.eq(r.epic)]
        try:old=one(r,members,path/'fields',False,changes)
        except (FileNotFoundError,AssertionError,ValueError,IndexError):
            if not partial:raise
            missing.append(r.epic);continue
        if past is not None:assert past.loc[r.epic,'clear']==old['clear']
        new=one(r,members,path/'fields',True,changes)
        assert new['clear'] or not old['clear']
        ratings.append(dict(run=run,legacy_clear=old['clear'],legacy_var_v=old['var_v'],**new))
    assert len(ratings)+len(missing)==sum(q.primary)
    return pd.DataFrame(ratings),pd.DataFrame([{**x,'run':run}for x in changes])
def audit(partial=False,output=None):
    verdict=[];edits=[]
    for name in ('compacts','twovisit','interlock'):
        where=Path('design')/name/'audit'if name!='interlock' or output is not None else P
        x,u=review(name,where,partial=partial and name=='interlock')
        verdict.append(x);edits.append(u)
        upgrade=x[x.clear&~x.legacy_clear]if len(x)else x
        print(name,len(x),len(u),'legacy',x.legacy_clear.sum()if len(x)else None,'new',x.clear.sum()if len(x)else None,'additional',list(upgrade.epic)if len(x)else[])
    allrows=pd.concat(verdict,ignore_index=True);m=pd.concat(edits,ignore_index=True)
    return allrows,m
if __name__=='__main__':
    quick='--pilot'in sys.argv
    q,b=audit(quick)
    if not quick:
        assert len(q)==97 and q.epic.is_unique
        emit(P/'comparison.csv',q);emit(P/'amplitudes.csv',b)
        emit(P/'field.csv',q[q.run=='interlock'])
