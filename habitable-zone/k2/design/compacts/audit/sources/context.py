"""Static DR3 and VSX checks in a conservative discovery neighborhood."""
from tiny import P,getone
from cone import sha
import numpy as np,pandas as pd
from pathlib import Path
import sys,json
from scipy.spatial import cKDTree
def sky(a,b):
    a=np.deg2rad(a);b=np.deg2rad(b)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)
def positions(a,b,pa,pb,dt):
    return sky(a+dt*pa/3.6e6/np.cos(np.deg2rad(b)),b+dt*pb/3.6e6)
def sep(x,y):
    return np.rad2deg(2*np.arcsin(np.clip(.5*np.linalg.norm(np.asarray(x)-np.asarray(y),axis=-1),0,1)))*3600
def extra(x):
    p=Path('../outer/pairir/stars.csv')
    h=sha(p.read_bytes()); assert h=='847fafadba94d27a65cf03f5cadc201830c3ac3b63b960e3028b7dcf0f4bd087'
    b=pd.read_csv(p,dtype={'tic':str,'source_id':str})
    both=[]
    for a in [x,b]:
        both.append([positions(a.ra16,a.dec16,a.pmra.fillna(0.),a.pmdec.fillna(0.),d)for d in (-17.5,-16.,0.,1.5,5.,11.,13.)])
    d=min(sep(r[:,None,:],s[None,:,:]).min()for r in both[0]for s in both[1])
    assert d>400 and not x.tid.isin(b.tic).any()and not x.Gaia.isin(b.source_id).any()
    print('Additional RV vs all',len(x),'checked at 49 epoch combinations',round(d,3))
    return dict(source='outer/pairir/stars.csv',sha256=h,n=len(b),epochs=49,nearest=d)
def one(r,m):
    g=getone('gaia',r,False);v=getone('vsx',r,False)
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
        v['source']=v['other'].map(g.Source).where(nearest<3.,'')
        moved=set(v.loc[(nearest<3.)&(matched!=0),'source'])
        n['identified']|=n.Source.isin(moved)
        q=v[~v.self].copy();q['dg']=q.bmag-target.Gmag
        j=v[v.self]
        own='|'.join(j.Type)
        eb=j.Type.str.contains('^E([ABW]|$)|ECL|ELL',regex=True).any()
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
def build(pilot=False):
    x=pd.read_csv(P/'guarded.csv',dtype={'epic':str,'tid':str,'Gaia':str,'center':str})
    y=x[x.group_clear]
    assert len(y)==81
    info=extra(y)
    d=[]
    for r in y[y.primary].itertuples():
        if pilot and not(P/f'fields/vsx_{r.epic}.tsv.json').exists():continue
        d.append(one(r,y[y.center==r.epic]))
    o=pd.DataFrame(d)
    print(o[['matched','quality','field','mixed','clear']].sum())
    print(o.loc[~o.clear,['epic','matched','quality','field','mixed','EB','peer_flag','var_v','var_g','bright']].to_string(index=False))
    if not pilot:
        assert len(o)==30
        o.to_csv(P/'field.csv',index=False,float_format='%.14g')
        (P/'rv.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':build('--pilot'in sys.argv)
