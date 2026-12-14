"""Campaign-specific sensitivity to pointing, flagged rows, flares and baselines."""
from coherent187 import *


def local_surface(c,x,span,roll,k=84):
    # Normalize by mean response as a function of detector coordinates and
    # time. No fit uses the central +/-0.20 d or any of the six candidate
    # windows. Extrapolation is particularly risky near the campaign ends.
    tc=x.time.to_numpy();fx=x.SAP.to_numpy();valid=np.isfinite(x[['x','y','SAP']]).all(axis=1).to_numpy().copy()
    valid &= (x.q.to_numpy()&MASK)==0
    train=valid&(~primary_mask(tc,c,1.60))&(x.fq.to_numpy()==0)&(x.q.to_numpy()==0)
    grid=np.column_stack([tc/span,x.x/roll,x.y/(roll*.45)])
    allref=np.flatnonzero(train)
    test=np.flatnonzero(valid)
    dist,which=cKDTree(grid[train]).query(grid[valid],k=k+60,workers=1)
    out=np.full(len(x),np.nan);sig=out.copy();eff=out.copy();drift=out.copy()
    for j,ii in enumerate(test):
        ix=allref[which[j]]
        keep=np.flatnonzero(abs(tc[ix]-tc[ii])>.20)[:k]
        ix=ix[keep]
        if len(ix)<k*.60:continue
        v=grid[ix]-grid[ii]
        a,b,z=v.T
        # Local quadratic in roll and time; center prediction is the intercept.
        X=np.column_stack([np.ones(len(a)),a,b,z,b*b,z*z,b*z,a*b,a*z,a*a])
        L=max(.23,dist[j,keep[-1]]*.60)
        weight=np.exp(-.5*np.sum(v**2,axis=1)/L**2)
        penalty=max(weight.sum(),1.)*np.array([0.,1.e-5,1.e-6,1.e-6,2.e-5,2.e-5,2.e-5,4.e-5,4.e-5,4.e-5])
        Y=fx[ix]
        w=weight.copy()
        for _ in range(3):
            Xt=X.T*w
            normal=Xt@X+np.diag(penalty)
            coeff=np.linalg.solve(normal,Xt@Y)
            resid=Y-X@coeff
            scatter=max(160.,mad(resid))
            w=weight/(1.+(resid/(3.75*scatter))**4)
        leverage=np.linalg.solve(normal,Xt)[0]
        out[ii]=(fx[ii]-coeff[0])/(1.+1.e-6*coeff[0])
        sig[ii]=scatter
        eff[ii]=1./max(np.sum(leverage**2),1.e-9)
        drift[ii]=np.min(dist[j,keep])
    return out,sig,eff,drift


def contemporaneous(c,x):
    members=[];curve=[];rows=[];cadences=[]
    t=x.time.to_numpy();d=clock()[2]
    for key,meta in receipts().items():
        if key[1]!=c or key[0]==E:continue
        raw=load(*key)
        tt=raw['TIME'];ff=raw['PDCSAP_FLUX'];q=raw['SAP_QUALITY']
        ok=(q==0)&np.isfinite(tt)&(ff>0.)&np.isfinite(ff)
        elapsed=tt[ok]
        vals=(ff[ok]/np.median(ff[ok])-1.)*1e6
        sig=scale(elapsed,vals)
        dis,idx=cKDTree(elapsed[:,None]).query(t[:,None])
        cells=np.where(dis<.38*CAD,vals[idx],np.nan)
        good=np.isfinite(cells)
        assert len(np.unique(idx[good]))==sum(good)
        curve.append(cells/sig)
        members.append(dict(**meta,sigma=sig,n_matching=int(sum(good))))
        stats=[]
        for j,center in centers(c):
            f=fit(t[good],cells[good],sig,center,d,1,1,3.)
            if f is not None:rows.append(dict(epic=key[0],campaign=c,j=j,**f))
            slab=(abs(t-center)<.12)&good
            side=(abs(t-center)<.28)&(abs(t-center)>.07)&good
            baseline=np.nanmedian(cells[side])
            for k in np.flatnonzero(slab):
                cadences.append(dict(epic=key[0],campaign=c,j=j,row=int(x.row.iloc[k]),tc=t[k],
                                     relative_ppm=cells[k]-baseline,sigma=sig))
    assert len(members)==17
    curves=np.array(curve)
    count=np.isfinite(curves).sum(0)
    med=np.full(len(x),np.nan)
    med[count>=5]=np.nanmedian(curves[:,count>=5],axis=0)
    return members,rows,cadences,med,count


def chronicle(c,x):
    out=[]
    for j,tc in centers(c):
        mask=abs(x.time-tc)<.36
        z=x.loc[mask].copy()
        z['j']=j;z['tc']=tc;z['dt_hr']=24.*(z.time-tc)
        out.extend(z.to_dict('records'))
    return out


def run():
    _,_,D0=clock()
    catalog=[];peers=[];ensemble=[];cadences=[];diagnoses=[];fits=[];per=[]
    for c in (5,18):
        x=frame(c).copy()
        members,checks,values,median,n=contemporaneous(c,x)
        catalog+=members;peers+=checks;ensemble+=values
        x['common_z']=median;x['n_common']=n
        for name,span,roll in [('raw_wide',6.,.108),('raw_tight',2.75,.066)]:
            v,s,e,drift=local_surface(c,x,span,roll)
            x[name]=v;x[name+'_sig']=s;x[name+'_effective']=e;x[name+'_distance']=drift
        cadences+=chronicle(c,x)
        for label in ('FCOR','SFF','PDC','raw_wide','raw_tight'):
            for mode in ('base','own','common','buffer'):
                keep=supported(x,label,mode)
                t=x.time.to_numpy()[keep];y=x[label].to_numpy()[keep]
                s=scale(t,y)
                key=dict(source=label,mask=mode,campaign=c)
                per.append(dict(**key,n=len(t),noise=s))
                for j,tc in centers(c):
                    a=fit(t,y,s,tc,D0,1,1,3.)
                    if a is not None:
                        fits.append(dict(**key,cycle=j,extra=bool(j%2),**a))
    table=pd.DataFrame(fits)
    for (label,mask),v in table.groupby(['source','mask']):
        for extra,sub in v.groupby('extra'):
            result=aggregate(sub.assign(cycle=sub.cycle//2).to_dict('records'))
            diagnoses.append(dict(source=label,mask=mask,extra=extra,**result))
    emit('peer_inventory',catalog);emit('peer_events',peers)
    emit('peer_windows',ensemble,True);emit('target_windows',cadences)
    emit('noise',per);emit('local',fits);emit('summary',diagnoses)
    print(pd.DataFrame(diagnoses).query('mask=="common"')[['source','extra','n','depth','err','z','drop']].round(3).to_string(index=False))


if __name__=='__main__':
    authorize(SEAL)
    run()
