"""Compare the calibrated colors and spectra with a coeval stellar pair."""
from hip_research_plots import *
from hip_sed import OUT,variants,BANDS
def plot(spin='0.0',n=2):
    raw=pd.read_csv(OUT/f'sed_{spin}_{n}.csv')
    ref=raw[raw.scenario=='reference'].copy()
    case=variants()[0]
    np.testing.assert_allclose(ref.chi,ref.phot+ref.spec,rtol=1e-10)
    np.testing.assert_allclose(ref.dchi,ref.chi-ref.chi.iloc[0],atol=1e-10)
    a=pd.DataFrame(dict(band=BANDS,apparent=case.y,absolute_uncorrected=case.obs,formal=case.err,
            sigma=np.sqrt(np.diag(case.C))))
    for name,q in [('one',0.),('near',.95),('two',1.)]:
        row=ref[np.isclose(ref.q,q)].iloc[0]
        a[name]=np.array([row['d'+k]for k in BANDS])
    a.to_csv(D/'sed_photometry.csv',index=False)
    raw.to_csv(D/'sed_profile.csv',index=False)
    f=plt.figure(figsize=(9.15,3.82))
    label(f,.037,.949,'HIP 8152    /    STELLAR LIGHT',10,TEAL,True)
    label(f,.963,.949,'MIST v1.2    •    0.50–13.8 Gyr',9.6,MUTED,True,'right')
    line(f,.037,.893,.963,.893)
    label(f,.102,.823,'Brightness across eight filters',11.3,INK,True)
    label(f,.574,.823,'Fit penalty for a second star',11.3,INK,True)
    ax=f.add_axes([.102,.168,.363,.53]);prep(ax)
    order=[0,6,1,5,7,2,3,4]
    a=a.iloc[order].reset_index(drop=True)
    x=np.arange(len(a))
    ax.bar(x,2.*a.sigma,bottom=-a.sigma,color=SHADE,width=.64)
    ax.axhline(0.,color='#9aabbc',lw=.95)
    for col,dy,c,mark in [('one',-.09,TEAL,'o'),('two',.09,COPPER,'D')]:
        ax.plot(x+dy,a[col],ls='none',marker=mark,mfc=c,mec='white',ms=6.2,mew=.55)
    ax.set(xticks=x,xticklabels=['B','BP','V','G','RP','J','H','Ks'],ylim=(-.173,.173),yticks=[-.15,-.075,0.,.075,.15])
    ax.set_ylabel('Model minus observed (mag)')
    for offset,col,name in [(0.,TEAL,'Single star'),(.139,COPPER,'Equal pair'),(.266,FADE,'±1σ range')]:
        label(f,.103+offset,.76,name,9.,col,True)
    label(f,.283,.052,'Photometric band',9.7,MUTED,ha='center')
    ax=f.add_axes([.576,.168,.373,.53]);prep(ax)
    ax.set(xlim=(.19,1.01),xticks=np.arange(.2,1.01,.2),ylim=(-1.,32.),yticks=[0,10,20,30])
    ax.set_ylabel('Change in χ²')
    for offset,key,c,name,style in [(0.,'reference',TEAL,'Reference','-'),(.11,'TKS',BLUE,'TKS spectra','--'),(.235,'noSpec',COPPER,'No spectra',':')]:
        sub=raw[(raw.scenario==key)&(raw.q>.1)]
        ax.plot(sub.q,sub.dchi,ls=style,lw=2.,c=c)
        label(f,.576+offset,.76,name,9.,c,True)
    label(f,.762,.052,'Initial mass ratio',9.7,MUTED,ha='center')
    out(f,'stellar')
if __name__=='__main__':plot()

