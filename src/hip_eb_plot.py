"""Illustrate meaningful differences between the two diluted stellar geometries.
Select by predicted depth nearest its median, not by observed residuals.
"""
from hip_eb_predict import BULK,EB,planned,intervals,SEC
from hip_research_plots import *
def episode(key,seed,run):
    d=pd.read_parquet(BULK/f'{key}_{seed}_2048.parquet')
    d=d[(d.n>0)&(d.frac>.9)&(d.both>0)].copy()
    rep=d.loc[(d.depth-d.depth.median()).abs().idxmin()]
    assert rep.run==run
    r=pd.read_parquet(next(EB.glob(f'main_{key}_{run}_*.parquet'))).iloc[int(rep.idx)]
    from types import SimpleNamespace
    p,tc,l,u,dp,fun=planned(SimpleNamespace(**r.to_dict()))
    assert abs(dp-rep.depth)<1e-6
    # Best temporal sampling, with no use of flux or local fit quality.
    allseg=[]
    for sec in SEC:
        t,y,er=intervals(sec)
        for j in range(int(np.floor((t.min()-tc)/p)),int(np.ceil((t.max()-tc)/p)+1)):
            cen=tc+p*j
            m=abs(t-cen)<.60
            x=t[m]-cen
            ii=(x>l)&(x<u)
            if ii.sum()<30 or min(sum(x<l),sum(x>u))<25:continue
            allseg.append((sum(ii),sum(m),cen,sec,x,y[m],er[m]))
    n,ns,cen,sec,x,y,er=max(allseg,key=lambda a:(a[0],a[1]))
    out=(x<l)|(x>u)
    X=np.c_[np.ones(len(x)),x]
    baseline=np.linalg.lstsq(X[out],y[out],rcond=None)[0]
    base=X@baseline
    a=pd.DataFrame(dict(hour=x*24.,flux=(y/base-1.)*1.e6,unc=er/base*1.e6,expected=-fun(x)))
    a['bin']=np.floor(a.hour*3.).astype(int)
    m=a.groupby('bin').agg(hour=('hour','mean'),flux=('flux','mean'),n=('hour','size'),model=('expected','mean'),e2=('unc',lambda x:np.sum(x**2)/len(x)**2))
    m['err']=np.sqrt(m.e2);m=m[m.n>=5]
    print(key,run,rep.idx,round(dp,2),round(cen,6),sec,len(a),len(m),round(n/(720.*(u-l)),4),round(m.flux.min(),1),round(m.flux.max(),1),flush=True)
    a.assign(sec=sec,btjd=cen+x,model_run=run,index_fit=rep.idx).to_csv(D/f'pair_{key}.csv',index=False)
    m.to_csv(D/f'pair_bins_{key}.csv')
    return a,m,fun,dp,cen,sec
def plot():
    f=plt.figure(figsize=(9.15,3.72))
    label(f,.037,.95,'DILUTED ECLIPSES    /    OUT-OF-SAMPLE WINDOWS',9.7,TEAL,True)
    label(f,.963,.95,'HIP 8152     •     Different flux scales',9.3,MUTED,True,'right')
    line(f,.037,.9,.963,.9)
    for j,(key,seed,run,title) in enumerate([('occult',180909,622872,'Large eclipse predicted'),('primary',180907,622871,'Small eclipse predicted')]):
        a,m,model,dp,cen,sec=episode(key,seed,run)
        x0=.105+j*.471
        ax=f.add_axes([x0,.175,.37,.506]);prep(ax)
        label(f,x0,.815,title,11.3,INK,True)
        label(f,x0,.74,f'Sector {sec}    /    BTJD {cen:.4f}    /    {dp:,.0f} ppm',9.7,MUTED)
        h=np.linspace(-10.5,10.5,800)
        mult=1.e-3 if not j else 1.
        ax.axhline(0.,color=FADE,lw=.85)
        use=abs(m.hour)<10.5
        points=m[use]
        ax.errorbar(points.hour,points.flux*mult,yerr=points.err*mult,ls='none',mfc=TEAL,mec='white',mew=.55,fmt='o',ms=4.3,ecolor=AQUA,elinewidth=.9,alpha=.97)
        ax.plot(h,-model(h/24.)*mult,c=COPPER,lw=1.9,zorder=4)
        ax.set(xlim=(-10.6,10.6),xticks=[-10,-5,0,5,10])
        if not j:ax.set(ylim=(-15.5,2.5),yticks=[-15,-10,-5,0],ylabel='Flux change (parts per thousand)')
        else:ax.set(ylim=(-1020.,1020.),yticks=[-900,-450,0,450,900],ylabel='Flux change (ppm)')
        label(f,x0+.185,.054,'Hours from predicted eclipse',9.7,MUTED,ha='center')
    out(f,'eclipses')
if __name__=='__main__':plot()

