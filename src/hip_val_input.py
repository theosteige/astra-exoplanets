"""Inputs for TRICERATOPS. Each phase bin contains the same number of 2-minute exposures."""
from hip_phot import *
V=Path('data/validation')
def contrast():
    for fname,tag in [('TOI266I-ef20191015-832_sensitivity.dat','g832'),('TOI266I-ef20191015-562_sensitivity.dat','g562'),('TIC164767175P-jl20190121r.dat','w832'),('TIC164767175P-jl20190121b.dat','w562'),('TOI266I-dc20181222-Brgamma_plot.tbl','pbr')]:
        p=Path('ref')/fname
        if tag=='pbr':
            f=np.loadtxt(p,skiprows=8,delimiter=',')[:,:2]
        else:
            lines=[[float(x) for x in r.strip().split()] for r in p.read_text().splitlines() if not r.startswith('#') and len(r.split())==2]
            f=np.array(lines)
        m=f[:,0].argsort()
        f=f[m];f[:,1]=np.maximum(0,np.minimum.accumulate(f[::-1,1])[::-1])
        # Interpolating a lower envelope avoids treating sensitivity dips as extra sensitivity.
        np.savetxt(V/f'{tag}.csv',f,delimiter=',',fmt='%.7f')
        print(tag,len(f),np.round(np.interp([.1,.2,.5,1.,1.2],f[:,0],f[:,1]),2))
def series(tag,field='PDCSAP_FLUX',extra=False,bin_n=9,degree=1,source=None,posterior=None):
    segs=getseg(field=field,extra=extra,degree=degree)
    if source:
        from hip_newseg import replace
        segs=replace(segs,source,degree=degree)
    v,pars=fit(segs)
    if posterior:
        a=pd.read_csv(OUT/'chains'/(posterior+'_params.csv')).set_index('par')['median']
        v.update(epoch=a.t0,period=a.p,durh=a.dur*24,k=a.k,b=a.impact)
        pars=[a.t0-EPH['long'][0],a.p-EPH['long'][1],a.k,a.impact,a.dur,a.u,a.v]
    z=[]
    for s in segs:
        tc=s.ref+pars[0]+s.cycle*pars[1]
        tr=transit(s.t-tc,v['period'],*pars[2:])
        y=s.local(tr)
        z.append(pd.DataFrame(dict(t=s.t,dt=s.t-tc,flux=y,sec=s.sec,err=s.err,tr=tr)))
    a=pd.concat(z,ignore_index=True).sort_values('dt').reset_index(drop=True)
    a.to_csv(V/f'phot_{tag}.csv',index=False)
    vdat=a[abs(a.dt)<.255].reset_index(drop=True)
    b=vdat.groupby(vdat.index//bin_n).agg(t=('dt','mean'),flux=('flux','mean'),width=('dt',lambda u:np.ptp(u)),sigma=('err',lambda u:np.sqrt(np.mean(u**2)/len(u))),n=('t','size'),model=('tr','mean'))
    b=b[b.n==bin_n].reset_index(drop=True)
    b['flux']=1.+b.flux*1.e-6
    b.to_csv(V/f'fold_{tag}.csv',index=False)
    noise1=np.std((a.flux-a.tr)[abs(a.dt)>.15],ddof=1)/np.sqrt(bin_n)
    noise2=np.std((b.flux-1.)*1.e6-b.model,ddof=1)
    noise3=np.median(b.sigma)
    use=max(noise1,noise2,noise3)
    info=dict(noise1=noise1,noise2=noise2,noise3=noise3,use=use,period=v['period'],duration=v['durh'],epoch=v['epoch'],depth=-np.min(a.tr),nraw=len(vdat),nbin=len(b),exptime=np.median(b.width)+1./720.,sectors=[s.sec for s in segs])
    (V/f'fit_{tag}.json').write_text(json.dumps(info,indent=1))
    print(tag,'bins',len(b),'sigma',np.round([noise1,noise2,noise3],1),'depth',np.round(info['depth'],1),'sampling',np.round(info['exptime']*1440,1))
if __name__=='__main__':
    contrast()
    series('clean')
    series('all',extra=True,bin_n=12)
    series('sap',field='SAP_FLUX')
    series('quad',degree=2)
    series('fine',bin_n=6)

    series('hybrid',source='hybrid',posterior='hybrid_gp')
    series('h12',source='hybrid',posterior='hybrid_gp',bin_n=12)
    series('h6',source='hybrid',posterior='hybrid_gp',bin_n=6)
    series('hquad',source='hybrid',degree=2,posterior='hybrid_gp')
    series('pmed',posterior='primary_gp')
    series('fmed',source='fast',posterior='fast_gp')
