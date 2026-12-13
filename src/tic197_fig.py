"""Publication graphics directly from saved measurements for WT 813."""
from hip_research_plots import *
import json
from pathlib import Path
from astropy.time import Time
from matplotlib.ticker import FuncFormatter
from hip_phot import transit
DIR=Path('results/tic197591675')
FIG=Path('figures/wt813');FIG.mkdir(parents=True,exist_ok=True)
RDATA=DIR/'figdata';RDATA.mkdir(parents=True,exist_ok=True)
S=[1,28,95,105,106];LAB={1:0,28:18,95:64,105:72,106:73}
def finish(f,key):
    f.savefig(FIG/(key+'.pdf'),metadata={'Title':'WT 813   /   '+key,'CreationDate':None,'ModDate':None})
    f.savefig(FIG/(key+'.png'),dpi=240)
    f.savefig(FIG/(key+'_small.png'),dpi=108)
    plt.close(f)
def series():
    a=pd.read_csv('data/validation/wt813/phot_main.csv')
    a['hour']=a.t*24.
    return a
def prepare(a,minutes=15.):
    z=[]
    g=a.copy();g['i']=np.floor(g.hour*60./minutes+.5)
    for i,q in g.groupby('i'):
        u=q.w/q.w.sum()
        z.append(dict(hour=u@q.hour,flux=u@q.flux/1.e3,sigma=np.sqrt(1./q.w.sum())/1.e3,
                      model=(u@q.model)/1.e3,n=len(q),sec=q.sec.iloc[0] if q.sec.nunique()==1 else 0))
    return pd.DataFrame(z)
def transit_art():
    a=series();m=pd.read_csv(DIR/'fit/main_summary.csv').set_index('param').med
    lo,hi=-5.,5.;b=prepare(a,12)
    print('range folded',b[b.hour.abs()<5.].flux.agg(['min','max']).round(2).tolist())
    tx=np.linspace(-5.5,5.5,1101)
    def mod(exp=120.):
        return transit(tx/24.,m.period,m.k,m.b,m.dur/24.,m.u,m.v,exp=exp/86400.,n=15)/1000.
    b.to_csv(RDATA/'combined_12min.csv',index=False)
    pd.DataFrame(dict(hour=tx,profile=mod())).to_csv(RDATA/'reference.csv',index=False)
    f=plt.figure(figsize=(9.60,6.58))
    headline(f,'WT 813     /     TESS PHOTOMETRY','TIC 197591675     •     provisional candidate','Five dips fit a period of 39.865 days',.956,.891)
    line(f,.037,.84,.963,.84)
    label(f,.097,.804,'All five visits',10.6,INK,True)
    label(f,.248,.804,'12-minute bins',9.6,MUTED)
    line(f,.697,.804,.730,.804,COPPER,2.2)
    label(f,.742,.804,'Shared transit model',9.6,MUTED)
    ax=f.add_axes([.098,.492,.856,.273]);prep(ax)
    ax.set(xlim=(-5.13,5.13),ylim=(-3.23,1.55),yticks=[-3,-2,-1,0,1],xticks=np.arange(-5,6))
    ax.axhspan(-.015,.015,color=FADE,lw=0.)
    ax.axvspan(-m.dur/2,m.dur/2,fc=WASH,alpha=.68,lw=0,zorder=-3)
    b=b[b.hour.abs()<=5.]
    ax.errorbar(b.hour,b.flux,yerr=b.sigma,fmt='o',mec='white',mew=.57,ms=5.8,mfc=TEAL,color=TEAL,ecolor=AQUA,elinewidth=1.15,zorder=3)
    ax.plot(tx,mod(),color='white',lw=3.5,zorder=4)
    ax.plot(tx,mod(),color=COPPER,lw=1.95,zorder=5)
    ax.set_xlabel('Hours from the fitted transit center',labelpad=5)
    ax.set_ylabel('Relative flux  /  parts per thousand',labelpad=4,fontsize=9.35)
    line(f,.037,.393,.963,.393)
    label(f,.037,.352,'Individual visits',10.4,INK,True)
    label(f,.225,.352,'30-minute bins, same axes across visits',9.1,MUTED)
    label(f,.691,.352,'●   Search',9.5,TEAL,True)
    label(f,.805,.352,'●   Follow-up',9.5,BLUE,True)
    for i,s in enumerate(S):
        left=.054+.186*i
        ax=f.add_axes([left,.14,.162,.145])
        q=a[a.sec==s]
        t=Time((q.btjd-q.t).median()+2457000.,format='jd',scale='tdb').strftime('%d %b %Y')
        color=TEAL if s in (1,105,106) else BLUE
        c=prepare(q,30)
        c.to_csv(RDATA/f's{s}_30min.csv',index=False)
        c=c[c.hour.abs()<=5.]
        print(s,t,len(q),c.flux.agg(['min','max']).round(2).tolist())
        prep(ax)
        ax.axvspan(-m.dur/2,m.dur/2,fc=WASH,alpha=.68,lw=0,zorder=-3)
        ax.set(yticks=[-4,-2,0,2],xticks=[-4,0,4],xlim=(-5.29,5.29),ylim=(-4.1,2.8))
        ax.tick_params(labelleft=(i==0),axis='y',labelsize=8.3,pad=3)
        ax.tick_params(axis='x',labelsize=8.4,pad=4)
        ax.axhline(0,color=FADE,lw=.7)
        ax.errorbar(c.hour,c.flux,yerr=c.sigma,fmt='o',ms=3.8,mew=.52,mec='white',mfc=color,ecolor=AQUA if color==TEAL else BLUE2,elinewidth=.8,zorder=2)
        ax.plot(tx,mod(q.exp.iloc[0]*86400.),color=COPPER,lw=1.25,zorder=3)
        label(f,left+.081,.307,'Sector '+str(s),9.5,color,True,'center')
        label(f,left+.081,.076,t,9.1,INK,False,'center')
    label(f,.039,.027,'Flux scaled to WT 813 A. Error bars show measurement noise. Both follow-up visits were in the TESS archive.',8.95,MUTED)
    finish(f,'transits')
if __name__=='__main__':transit_art()
