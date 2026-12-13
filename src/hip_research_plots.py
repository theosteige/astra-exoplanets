"""Research note graphics. All plotted observations and estimated quantities are tabulated."""
from hip_draw import *
from matplotlib.ticker import FuncFormatter,FixedLocator,NullLocator
from matplotlib.patches import FancyArrowPatch
import matplotlib.patheffects as pe
def headline(f,section,right,title,y=.941,sub=.846):
    label(f,.037,y,section,10,TEAL,True)
    label(f,.963,y,right,9.3,MUTED,True,'right')
    label(f,.037,sub,title,18.5,INK,font=SERIF)
def prep(ax,vertical=False):
    ax.tick_params(which='major',length=0,pad=5)
    for k in ['left','bottom']:ax.spines[k].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(True,axis='x' if vertical else 'y',lw=.65,c=GRID)
def clean_num(x,d=''):
    return f'{x:g}'.replace('-','−')
def spectrum():
    a=pd.read_csv(D/'periodogram.csv')
    f=plt.figure(figsize=(9.15,5.45))
    headline(f,'TESS     /     RESIDUAL SEARCH','HIP 8152     •     381,134 trial frequencies','The strongest dip recurs every 40.75 days',.948,.87)
    x=.113;w=.831
    line(f,.039,.819,.963,.819)
    for i,(tag,y,name) in enumerate([('full',.54,'After masking the two known planets'),('subtracted',.204,'After also removing the 40.75-day model')]):
        ax=f.add_axes([x,y,w,.222]);prep(ax)
        ax.set_xscale('log');ax.set(xlim=(.45,46.),ylim=(2,12.9),yticks=[4,6,8,10,12])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_locator(FixedLocator([.5,1,2,3,5,8,13,20,30,42]))
        ax.xaxis.set_major_formatter(FuncFormatter(clean_num))
        ax.tick_params(labelbottom=i==1)
        ax.set_ylabel('Box score',labelpad=7)
        for col,c in [('invert','#a5b4c0'),('dip',TEAL if not i else BLUE)]:
            v=a[(a.name==tag)&(a.series==col)].sort_values('period')
            ax.plot(v.period,v.score,color=c,lw=.80 if col=='dip' else .79,zorder=1)
        label(f,x,y+.244,name,10.2,INK,True)
        peak=v.loc[v.score.idxmax()]
        ax.plot([peak.period],[peak.score],marker='o',mec='white',mew=1.1,mfc=COPPER,ms=6.6,zorder=3)
        target=(37.5,11.9) if i==0 else (5.27,9.8)
        ax.annotate(f'{peak.period:.4f} d    /    {peak.score:.2f}',xy=(peak.period,peak.score),xytext=target,
                    va='center',ha='right',fontsize=10.1,fontweight='bold',color=COPPER)
        if not i:
            line(f,.645,y+.244,.672,y+.244,TEAL,1.6)
            label(f,.683,y+.244,'Dips',9.3,MUTED)
            line(f,.757,y+.244,.784,y+.244,'#a5b4c0',1.6)
            label(f,.793,y+.244,'Brightenings',9.3,MUTED)
        else:
            ax.set_xlabel('Trial period in days  ·  logarithmic scale',labelpad=5)
            ax.text(6.55,9.7,'Previously reported inner candidate',size=9.4,ha='left',va='center',color=MUTED)
            line(f,.645,y+.244,.672,y+.244,BLUE,1.6)
            label(f,.683,y+.244,'Dips',9.3,MUTED)
            line(f,.757,y+.244,.784,y+.244,'#a5b4c0',1.6)
            label(f,.793,y+.244,'Brightenings',9.3,MUTED)
    line(f,.039,.091,.963,.091)
    label(f,.04,.053,'Each interval shows the best box score in that period range. The scores rank peaks and have no probability scale.',9.25,MUTED)
    out(f,'search')
def velocity():
    a=pd.read_csv(D/'velocity_bc_phase.csv')
    trials=pd.read_csv(R/'rv_bayes.csv')
    q=trials[trials.base=='bc'].set_index('test')
    f=plt.figure(figsize=(9.15,7.58))
    headline(f,'RADIAL VELOCITY     /     120 EPOCHS','HIP 8152     •     2019–2022','The velocity signal is stronger in the Keck spectra',.963,.904)
    line(f,.039,.86,.963,.86)
    z=q.loc['gp']
    phi=np.linspace(-.5,.5,501);s=-np.sin(phi*2*np.pi)
    for i,(ins,x,c,lo,hi,nm,yt) in enumerate([('HIRES',.099,TEAL,-13.5,14,'Keck   /   HIRES',[-10,-5,0,5,10]),
                                              ('ESPRESSO',.572,BLUE,-4.6,4.6,'VLT   /   ESPRESSO',[-4,-2,0,2,4])]):
        sel=a[a.inst==ins]
        label(f,x,.821,nm,10.7,INK,True)
        label(f,x+.371,.821,f'{len(sel)} velocities',9.7,MUTED,False,'right')
        ax=f.add_axes([x,.586,.371,.205]);prep(ax)
        ax.set(xlim=(-.52,.52),ylim=(lo,hi),yticks=yt,xticks=[-.5,-.25,0,.25,.5])
        ax.tick_params(pad=4)
        ax.xaxis.set_major_formatter(FuncFormatter(clean_num))
        ax.axhline(0,color='#bac8d1',lw=.86,zorder=-2)
        ax.axvline(0.,color='#bbc7d5',lw=.8,dashes=(3,3),zorder=-2)
        ax.set_ylabel('Velocity (m/s)',labelpad=6,size=9.2)
        ax.set_xlabel('Phase from mid-transit',labelpad=5,size=9.3)
        ax.errorbar(sel.phase,sel.corrected,yerr=sel.err,fmt='o',mfc=c,mec='white',mew=.55,ms=4.9,
                    ecolor=AQUA if not i else BLUE2,elinewidth=.9,zorder=2)
        ax.fill_between(phi,s*(z.K-z.mlo),s*(z.K+z.mhi),color='#f3dacf',lw=0,zorder=0)
        ax.plot(phi,s*z.K,c=COPPER,lw=1.6,zorder=3)
    line(f,.04,.493,.066,.493,COPPER,1.6)
    label(f,.078,.493,'Joint circular fit and 68% interval. Points retain stellar variability. Error bars show formal errors only.',9.25,MUTED)
    line(f,.039,.464,.963,.464)
    label(f,.04,.426,'Tests at the transit period and phase',10.7,INK,True)
    label(f,.945,.426,'Signed semi-amplitude, m/s',9.5,MUTED,True,'right')
    rows=[('gp_Konly','Keck alone'),('gp_Vonly','VLT alone'),('gp_early','First 59 epochs'),('gp_late','Last 61 epochs'),
          ('coherent','Activity fixed to this period'),('gp_out','Outside all transit windows'),('gp','Combined, correlated noise')]
    ax=f.add_axes([.366,.144,.368,.258]);prep(ax,True)
    ax.set(xlim=(-.65,4.1),ylim=(len(rows)-.5,-.5),xticks=[0,1,2,3,4],yticks=[])
    ax.axvline(0,c=FADE,dashes=(3,3),lw=.95,zorder=-2)
    for i,(k,desc) in enumerate(rows):
        y=.144+.258*(1.-(i+.5)/len(rows))
        v=q.loc[k]
        c=TEAL if k in ['gp','gp_Konly'] else (BLUE if k=='gp_Vonly' else MUTED)
        label(f,.04,y,desc,10.1,INK,k=='gp')
        label(f,.946,y,f'{v.K:.2f}   [{v.K-v.mlo:.2f}, {v.K+v.mhi:.2f}]',9.6,c,k=='gp','right')
        ax.plot([v.qlo,v.qhi],[i,i],lw=1,c=c,alpha=.68)
        ax.plot([v.K-v.mlo,v.K+v.mhi],[i,i],lw=3,c=c)
        ax.plot([v.K],[i],ms=6.5,mec='white',mew=.9,mfc=c,marker='o')
    line(f,.04,.097,.963,.097)
    label(f,.04,.065,'We subtract the two known orbits and a zero point for each spectrograph. The panels use different velocity scales.',9.15,MUTED)
    label(f,.04,.035,'Thick bars span 68% of each posterior and thin bars span 95%. The tests reuse observations.',9.15,MUTED)
    out(f,'velocities')
if __name__=='__main__':
    for name in sys.argv[1:] or ['spectrum','velocity']:
        globals()[name]()

