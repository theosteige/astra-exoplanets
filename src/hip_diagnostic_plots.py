"""Vetting figures showing uncertainties and failure modes."""
from hip_research_plots import *
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Circle
def fmt(y,d=''):
    return f'{y:,.0f}'.replace('-','−')
def engineering():
    from hip_auxlikelihood import projector,basis,grid,robust
    from scipy.special import softmax
    r=R/'engineering'
    a=pd.read_csv(r/'series.csv');q=pd.read_csv(r/'controls.csv')
    x=a.btjd.to_numpy()
    t=(x-1382.4223968351143)*24
    y=(a.raw-a.cm).to_numpy()
    m=-(a.b+a.outer).to_numpy()
    h=(y-m)[:,None];X=basis(x)
    sig=robust(np.diff(y))/np.sqrt(2.)
    trend=[];logp=[]
    # Conditional on the two nominal published display templates, fit just
    # linear baseline coefficients. Marginalize the GP scales as in the test.
    for amp,rho in grid():
        const,apply=projector(x,X,np.full(len(t),sig),amp,rho)
        logp.append(const-.5*(apply(h)**2).sum())
        trend.append((X@apply(h,coef=True)).ravel())
    linefit=softmax(logp)@np.array(trend)
    v=y-linefit
    z=pd.DataFrame(dict(btjd=x,hours=t,flux=v,b=-a.b,outer=-a.outer,both=m,trend=linefit,err=sig))
    z.to_csv(D/'engineering.csv',index=False)
    groups=np.floor(t*4)
    u=z.groupby(groups).agg(h=('hours','mean'),flux=('flux','mean'),n=('flux','size'))
    u['err']=sig/np.sqrt(u.n)
    u.to_csv(D/'engineering_15.csv',index=False)
    f=plt.figure(figsize=(9.15,5.95))
    headline(f,'TESS     /     ENGINEERING DATA','Sector 3     •     September 2018','Two predicted transits overlap in a flagged window',.949,.88)
    line(f,.038,.827,.962,.827)
    ax=f.add_axes([.12,.37,.82,.356]);prep(ax)
    ax.set(ylabel='Relative flux  (ppm)',xlim=(-9.45,3.7),ylim=(-2600,1450),
           xticks=[-9,-7,-5,-3,-1,0,1,3],yticks=[-2000,-1000,0,1000])
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
    ax.set_xlabel('Hours from the predicted 40.75-day transit center',labelpad=5)
    ax.scatter(t,v,c=FADE,s=3,lw=0,alpha=.26)
    ax.axvspan(t.max(),3.9,lw=0,color=SHADE,zorder=0)
    ax.text(3.21,-550,'No data used',ha='center',va='center',size=8.4,color=MUTED,rotation=90)
    ax.axvline(-2.25,c=BLUE,lw=.7,ls=(0,(3,4)),alpha=.56)
    ax.axvline(0.,c=COPPER,lw=.7,ls=(0,(3,4)),alpha=.56)
    ax.plot(t,-a.b,c=BLUE,lw=2.2)
    ax.plot(t,m,c=COPPER,lw=2.0)
    ax.errorbar(u.h,u.flux,yerr=u.err,fmt='o',ms=4.55,color=TEAL,ecolor=AQUA,lw=.8,mec='white',mew=.5)
    for x0,col,txt in [(.124,TEAL,'15-minute means'),(.35,BLUE,'Known planet b'),(.563,COPPER,'Planet b with the candidate')]:
        line(f,x0,.782,x0+.031,.782,col,1.9)
        label(f,x0+.04,.782,txt,9.4,MUTED)
    line(f,.038,.244,.962,.244)
    label(f,.04,.196,'Kept out of the fit',10.5,INK,True)
    label(f,.04,.147,'The spacecraft lost fine pointing before egress. The 349 measurements',9.3,MUTED)
    label(f,.04,.109,'shown have a comparison-star correction and a fitted straight baseline.',9.3,MUTED)
    label(f,.04,.071,'Transit shapes and depths come from the other visits. Error bars show',9.3,MUTED)
    label(f,.04,.033,'white noise alone. Correlated noise enters the model comparison.',9.3,MUTED)
    line(f,.605,.04,.605,.21)
    label(f,.637,.196,'When both depths are fitted',10.5,INK,True)
    for y0,k,col,num in [(.136,'Planet b',BLUE,'615  −111 / +103'),(.082,'Candidate',COPPER,'840  −171 / +175')]:
        label(f,.637,y0,k,9.5,col,True)
        label(f,.959,y0,num,9.1,col,False,'right',MONO)
    label(f,.637,.033,'Parts per million, 68% intervals',9.0,MUTED)
    out(f,'overlap')
def pixels():
    p=R/'pixels'
    summary=pd.read_csv(R/'prf_summary.csv').set_index('tag')
    base=np.load(p/'base_prfgrid.npz');x=base['x'];z=base['z']
    # Positive dip amplitudes only. These are relative profile losses.
    d=.5*(np.max(z)**2-np.maximum(z,0.)**2)
    f=plt.figure(figsize=(9.15,7.35))
    headline(f,'TESS     /     SOURCE POSITION','HIP 8152     •     Four visits','The dimming is consistent with the target star',.956,.896)
    line(f,.038,.85,.963,.85)
    cmap=LinearSegmentedColormap.from_list('flux',['#eef3f5','#9ed1ce','#308890','#123449'])
    diff=LinearSegmentedColormap.from_list('lost',['#234d87','#d5e5f5','#f3f5f6','#f4d3b6','#a83511'])
    label(f,.04,.807,'Detector images',10.7,INK,True)
    label(f,.518,.807,'Joint position on the sky',10.7,INK,True)
    label(f,.198,.757,'Starlight',9.3,TEAL,True,'center')
    label(f,.365,.757,'Missing light',9.3,COPPER,True,'center')
    npz={}
    for i,(sec,cad,cy) in enumerate([(30,120,-53),(97,20,-8),(107,120,0),(108,120,1)]):
        a=np.load(p/f'p{sec}_{cad}_clean_motion_long_{cy}.npz')
        bottom=.591-.152*i
        label(f,.042,bottom+.089,f'S{sec}',10.1,INK,True)
        label(f,.042,bottom+.056,f'{cad} s',8.9,MUTED)
        for name in ['pref','loss','xstar','ystar','mask']:npz[f's{sec}_{name}']=a[name]
        for j,key in enumerate(['pref','loss']):
            ax=f.add_axes([.114+.167*j,bottom,.168,.141])
            y=a[key]
            if j:
                m=np.nanmax(abs(y))
                ax.imshow(y,origin='lower',cmap=diff,vmin=-m,vmax=m,interpolation='nearest')
                ax.contour(a['mask'].astype(float),levels=[.5],linewidths=.65,colors=[MUTED],origin=None)
            else:ax.imshow(y,origin='lower',cmap=cmap,interpolation='nearest',vmin=0.)
            h,k=float(a['xstar']),float(a['ystar'])
            ax.scatter(h,k,s=30,c='white',marker='+',linewidths=1.9)
            ax.scatter(h,k,s=30,c=INK,marker='+',linewidths=.8)
            ax.set(xlim=(-.5,10.5),ylim=(-.5,10.5))
            ax.axis('off')
    line(f,.479,.135,.479,.823)
    ax=f.add_axes([.577,.373,.34,.408]);prep(ax)
    ax.set_aspect('equal');ax.grid(False)
    ax.contourf(x,x,d,levels=[0.,1.,3.,6.,12.,20.,50.,100.,160.],
        colors=['#084255','#136372','#3b8f90','#88bdb8','#c8e1df','#e5eff0','#eff5f6','#f4f7f9'])
    ax.contour(x,x,d,levels=[1.,3.,6.,12.,20.,50.],colors=['white'],linewidths=.48)
    ax.axvline(0.,color=FADE,lw=.65,ls=(0,(3,4)))
    ax.axhline(0.,color=FADE,lw=.65,ls=(0,(3,4)))
    ax.set(xlim=(11.,-11.),ylim=(-11.,11.),xticks=[-10,-5,0,5,10],yticks=[-10,-5,0,5,10],xlabel='East offset  (arcsec)',ylabel='North offset  (arcsec)')
    ax.scatter(0.,0.,marker='+',c='white',s=72,lw=1.6,zorder=4)
    for k,lab,off,c,sym in [('base','40.75 d',(-5.45,5.8),COPPER,'o'),('b','b',(5.7,-6.4),BLUE,'D'),('raw','No motion fit',(-3.2,8.15),MUTED,'s')]:
        r=summary.loc[k]
        ax.scatter(r.east,r.north,marker=sym,edgecolors='white',c=c,s=37,lw=.85,zorder=3)
        ax.annotate(lab,xy=(r.east,r.north),xytext=off,ha='center',va='center',fontsize=8.9,color=c,fontweight='bold',
            arrowprops=dict(arrowstyle='-',color=c,shrinkA=2,shrinkB=4,linewidth=.9))
    ax.text(-10.,-9.6,'+  HIP 8152',fontsize=8.9,color=INK,ha='right')
    label(f,.518,.278,'Offset from HIP 8152',10.4,INK,True)
    for i,(key,k) in enumerate([('Four visits with motion fit','base'),('Known planet b','b'),('Four visits without motion fit','raw')]):
        label(f,.518,.238-.042*i,key,9.5,MUTED)
        label(f,.951,.238-.042*i,f'{summary.loc[k,"sep"]:.2f}″',9.7,TEAL if not i else INK,True,'right')
    line(f,.038,.105,.963,.105)
    label(f,.04,.066,'A cross marks HIP 8152. Each stamp has its own scale and orientation. Orange shows dimming, blue shows brightening.',9.1,MUTED)
    label(f,.04,.032,'Darker contours indicate a better fit. The inferred offset changes with the pointing correction. Close blends remain unresolved.',9.1,MUTED)
    np.savez_compressed(D/'positions.npz',**npz,grid=x,loss=d)
    out(f,'location')
if __name__=='__main__':
    engineering();pixels()

