"""Positions from three SPOC stamps, with controls and separate centroid checks."""
from toi2493_alias import *
from toi2493_catalog import field
from hip_pixels import fitpatch,combine
from pixels import grab
from scipy.ndimage import shift
CYCLES={33:0,98:23,107:26,110:27}
@lru_cache(None)
def data(sec):
    p=grab((TIC,sec))
    with fits.open(p) as z:
        a=z[1].data
        width=1.45
        mid=TREF+CYCLES[sec]*P
        ok=(a['QUALITY']==0)&(abs(a['TIME']-mid)<width)
        tab={k:a[k][ok].astype(float) for k in ['TIME','FLUX','POS_CORR1','POS_CORR2','FLUX_BKG','CADENCENO']}
        mask=(z[2].data&2)>0
        hdr=z[2].header
        s=local(TIC,sec)
        i=np.searchsorted(s['CADENCENO'],tab['CADENCENO'])
        assert np.array_equal(s['CADENCENO'][i],tab['CADENCENO'])
        assert np.max(abs(s['TIME'][i]-tab['TIME']))<1.e-6
        tab['SAP_BKG']=s['SAP_BKG'][i]
    return tab,mask,hdr
def measurement(sec,span=1.,point='motion',time_shift=0.,width=WIDTH):
    a,mask,wh=data(sec)
    t=a['TIME']-TREF-P*CYCLES[sec]-time_shift
    keep=abs(t)<span
    F=a['FLUX'][keep].reshape(keep.sum(),-1)
    t=t[keep]
    X=np.column_stack([np.ones(len(t)),t])
    if point!='none':
        X=np.c_[X,a['POS_CORR1'][keep],a['POS_CORR2'][keep]]
    if 'bkg'in point:X=np.c_[X,a['SAP_BKG'][keep]]
    if 'quad'in point:X=np.c_[X,t*t]
    if 'step'in point:
        for z in np.flatnonzero(np.diff(t)>.065):
            if z>28 and len(t)-z>28:X=np.c_[X,(t>=t[z+1]).astype(float)]
    finite=np.isfinite(F).all(1)&np.isfinite(X).all(1)
    F=F[finite];X=X[finite];t=t[finite]
    X[:,1:]-=X[:,1:].mean(0);X[:,1:]/=X[:,1:].std(0)
    h=trapezoid(t,width)
    mat=np.column_stack([X,-h])
    p=np.linalg.pinv(mat)
    beta=p@F;loss=beta[-1]
    res=F-mat@beta
    pref=np.median(F[h==0],0).reshape(mask.shape)
    scores=p[-1,:,None]*res
    blocks=np.floor((t-t.min())*48).astype(int)
    sb=np.zeros((blocks.max()+1,scores.shape[1]))
    np.add.at(sb,blocks,scores);sb*=np.sqrt(len(t)/(len(t)-mat.shape[1]))
    agg=np.vstack([loss[None,:],sb]).reshape(-1,*mask.shape)
    z,cov,off=fitpatch(agg,pref,mask,wh)
    white=fitpatch(np.vstack([loss[None,:],scores]).reshape(-1,*mask.shape),pref,mask,wh)[0]
    res0=dict(z,sec=sec,baseline=point,span=span,nobs=len(t),w_e=white.get('de'),w_n=white.get('dn'),wse_e=white.get('se_e'),wse_n=white.get('se_n'))
    y,x=np.indices(mask.shape)
    rad=np.hypot(x+1-wh['CRPIX1'],y+1-wh['CRPIX2'])
    for key,m in [('sap',mask),('core',rad<1.2),('small',rad<1.6),('mid',rad<2.2),('outside',mask&(rad>=1.2)),('large',rad<3.)]:
        if m.sum()==0:continue
        fac=m.ravel()*1.e6/pref[m].sum()
        res0.update({key:loss@fac,key+'_se':max(np.linalg.norm(sb@fac),np.linalg.norm(scores@fac))})
    if point=='motion' and span==1.:
        noise=np.maximum(np.linalg.norm(scores,axis=0),np.linalg.norm(sb,axis=0)).reshape(mask.shape)
        np.savez_compressed(out/f's{sec}_image.npz',before=pref,loss=agg[0],blocks=agg[1:],unc=noise,mask=mask,
            r=rad,xc=wh['CRPIX1']-1,yc=wh['CRPIX2']-1,cd=WCS(wh,naxis=2).pixel_scale_matrix*3600)
    return res0
def gaia_tests():
    # Diagnostic translated empirical image test for close neighbours. Include
    # independent scalar sky and allow the flux loss to be freely fitted.
    d=field()
    rows=[]
    for sec in [33,98,107]:
        with np.load(out/f's{sec}_image.npz') as h:
            prof=h['before'];r=h['r'];sky=np.median(prof[r>3.25])
            fl=np.where(r<3.25,prof-sky,0.)
            fl/=fl.sum()
            sub=(r<3.95)
            y=h['loss'][sub]
            err=h['unc'][sub]
            m=h['cd']
            for i,w in d[d.sep<=67].iterrows():
                px=np.linalg.solve(m,np.array([w.east-d.east.iloc[0],w.north-d.north.iloc[0]]))
                new=shift(fl,px[::-1],order=3,prefilter=True)
                mat=np.column_stack([new[sub],np.ones(len(y))])
                h0=np.linalg.pinv(mat/err[:,None])
                b=h0@(y/err)
                residual=y-mat@b
                sn=b[0]/np.linalg.norm(h0[0])
                seblock=np.linalg.norm((h['blocks'][:,sub]/err)@h0[0])
                rows.append(dict(sec=sec,source_id=int(d.loc[i,'source_id']),sep=w.sep,dx=px[0],dy=px[1],loss=b[0],se=seblock,
                    snr=b[0]/seblock,chi2=np.sum((residual/err)**2),naive_snr=sn))
    a=pd.DataFrame(rows)
    a.to_csv(out/'translated.csv',index=False)
    print(a.groupby(['source_id','sep']).agg(sum_chi=('chi2','sum'),snr_mean=('snr','mean')).sort_values('sum_chi').head(5).round(3))
def run():
    rows=[measurement(sec,span,point) for span in [.60,.8,1.,1.32]for point in ['motion','motion+bkg','motion+bkg+step','quad','none'] for sec in [33,98,107]]
    d=pd.DataFrame(rows)
    d.to_csv(out/'pixel_depths.csv',index=False)
    tab=[]
    for (p,s),k in d.groupby(['baseline','span']):
        m,e,r,zz=combine(k)
        tab.append(dict(baseline=p,span=s,e=m[0],n=m[1],e_err=e[0],n_err=e[1],dist=r,significance=zz))
    a=pd.DataFrame(tab)
    a.to_csv(out/'pixel_combo.csv',index=False)
    print(d[(d.baseline=='motion')&(d.span==1.)][['sec','flux_z','de','dn','se_e','se_n','sap','sap_se','core','core_se']].round(3).to_string(index=False))
    print(a[a.span==1.].round(3).to_string(index=False))
    gaia_tests()
if __name__=='__main__':run()
