"""Regenerate the vector figures in the discovery note from packaged products."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse
from matplotlib.ticker import FuncFormatter,FixedLocator
from localize import frames,image,position
D=Path(__file__).resolve().parent
F=D/'figures';A=D/'inputs';C=D/'checks'
ink='#152e43';dim='#436174';teal='#006d70';blue='#28669d';rust='#a04420'
pale='#e5f3f1';gold='#f9eade';grid='#d7e2e7';white='#ffffff'
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.labelcolor':dim,'text.color':ink,
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':grid,'axes.labelsize':8.8,
    'axes.titlelocation':'left','axes.titlesize':9.8,'axes.titleweight':'bold','font.size':8.4,
    'xtick.color':dim,'ytick.color':dim,'xtick.labelsize':8.3,'ytick.labelsize':8.3,
    'xtick.major.size':2.8,'ytick.major.size':2.8,'xtick.major.pad':3,'ytick.major.pad':3,
    'axes.axisbelow':True,'svg.fonttype':'path','svg.hashsalt':'tess425','axes.unicode_minus':True})
def finish(fig,tag):
    out=output/(tag+'.svg')
    fig.savefig(out,format='svg',metadata={'Date':None,'Creator':'TOI-2215 archival analysis'})
    out.write_text('\n'.join(line.rstrip() for line in out.read_text().splitlines())+'\n')
    plt.close(fig)
def axis(ax,way='y'):
    ax.grid(True,axis=way,lw=.58,color=grid)
    ax.tick_params(length=0)
def headline(ax,a,b,c=teal):
    ax.text(0.,1.055,a,transform=ax.transAxes,va='bottom',ha='left',color=c,size=9.4,weight='bold')
    ax.text(1.,1.055,b,transform=ax.transAxes,va='bottom',ha='right',color=dim,size=8.3)
def folded():
    v=json.loads((F/'visit_data.json').read_text())['pdc']
    fig,axs=plt.subplots(1,2,figsize=(7.1,2.38),sharey=True)
    fig.subplots_adjust(left=.089,right=.99,bottom=.215,top=.826,wspace=.11)
    for ax,(tag,ix,head,sub,c) in zip(axs,[('discovery',3,'Discovery','7 transits',teal),('forecast',0,'Earlier archive','2 transits',rust)]):
        h,y,e,_,_,_=np.array(v['fold'][tag]['30']).T
        u,z,_=np.array(v['rows'][ix]['curve']).T
        axis(ax)
        ax.axhline(0,color=dim,lw=.67,alpha=.65)
        ax.axvspan(-1.78336,1.78336,fc=pale if ix else gold,alpha=.58,lw=0)
        ax.plot(u,z,color=ink,lw=1.55,zorder=3)
        ax.errorbar(h,y,yerr=e,fmt='o',color=c,ms=4.5,lw=.83,mec=white,mew=.56,capsize=1.8,zorder=5)
        headline(ax,head,sub,c)
        ax.set(xlim=(-5.6,5.6),xticks=[-4,-2,0,2,4],ylim=(-2040,1110),yticks=[-2000,-1000,0,1000])
        ax.set_xlabel('Hours from predicted midpoint')
    axs[0].set_ylabel('Relative flux (ppm)')
    finish(fig,'folded')
def epochs():
    tab=json.loads((F/'visit_data.json').read_text())['pdc']['rows']
    fig,ax=plt.subplots(figsize=(7.1,3.18))
    fig.subplots_adjust(left=.309,right=.795,bottom=.17,top=.89)
    ax.axvspan(0,500,fc='#eff3f6',lw=0)
    ax.axvline(1255.849748,color=dim,lw=.9,ls=(0,(3,3)))
    for j,(x,t) in enumerate([(0.0,'Sector'),(.151,'Cycle'),(.289,'Date in TDB'),(1.047,'Depth (ppm)')]):
        ax.text(x-.607 if j<3 else x,1.05,t,transform=ax.transAxes,size=8.6,weight='bold',va='bottom',color=ink)
    axis(ax,'x')
    for i,r in enumerate(tab):
        c=rust if i<2 else teal
        if i==2:ax.axhline(1.5,xmin=0,xmax=1,color=grid,lw=.8)
        x=r['dep'];e=r['se']
        ax.errorbar(x,i,xerr=e,fmt='o',color=c,ms=5,mec=white,mew=.65,capsize=2,lw=1.2)
        for u,txt in [(-.607,str(r['s'])),(-.456,str(r['cy']).replace('-','−')),(-.318,r['date']+(' *' if r['mix']else '')),(1.047,f'{x:,} ± {e}')]:
            ax.text(u,i,txt,transform=ax.get_yaxis_transform(),va='center',ha='left',size=8.7,color=c if u<-.38 else ink)
    ax.set(ylim=(8.63,-.6),yticks=[],xlim=(0.,2500.),xticks=[0,500,1000,1500,2000,2500],xlabel='Depth at the fixed clock (ppm)')
    finish(fig,'epochs')

def phase():
    # Direct recalculation on the saved whole-sector noise parameters.
    import model as m
    with m.tempfile.TemporaryDirectory()as temp:
        m.setup(temp)
        d=pd.concat([m.phases(m.normalize(k),4096)for k in m.SALL])
        a=m.combine(d)
    w=(abs(a.days)>1.5*m.body(0).days)&(a.den>.50*a.loc[a.phase==0,'den'].iloc[0])
    fig,ax=plt.subplots(figsize=(7.1,2.23))
    fig.subplots_adjust(left=.082,right=.981,top=.938,bottom=.228)
    axis(ax)
    ax.axhline(0,lw=.6,color=dim)
    ax.axvspan(-.01565,.01565,color=pale,lw=0)
    ax.plot(a.phase,a.z,lw=.86,color='#adbfc8')
    ax.plot(a.phase,np.where(w,a.z,np.nan),lw=.9,color=blue)
    ax.plot(a.phase,np.where(abs(a.phase)<=.01565,a.z,np.nan),lw=1.28,color=teal)
    ax.scatter([0],[a.loc[a.phase==0,'z'].iloc[0]],s=24,c=teal,edgecolor=white,lw=.55,zorder=5)
    ax.annotate('Predicted phase   +10.40',xy=(0,10.405),xytext=(.058,9.5),size=9,color=teal,weight='bold',
              arrowprops=dict(arrowstyle='-',lw=.65,color=teal))
    ax.annotate('Strongest control   +3.38',xy=(.260986,3.38),xytext=(.142,5.9),size=8.4,color=blue,
              arrowprops=dict(arrowstyle='-',lw=.55,color=blue))
    ax.set(xlim=(-.5,.5),ylim=(-4.5,12.35),xticks=[-.5,-.25,0,.25,.5],yticks=[-4,0,4,8,12],
            xlabel='Phase shift in units of the 14.245-day period',ylabel='Local score')
    finish(fig,'phase')

def location():
    v=list(map(image,frames()));xy,V,cost=position(v)
    xy2,V2,_=position([x for x in v if x.s!=94])
    field=pd.read_csv(A/'field.csv')
    fig=plt.figure(figsize=(7.1,3.05))
    g=fig.add_gridspec(1,2,left=.083,right=.986,bottom=.175,top=.82,width_ratios=(1.04,1.),wspace=.285)
    a=fig.add_subplot(g[0]);b=fig.add_subplot(g[1])
    for q in [a,b]:axis(q,'both')
    a.set_aspect('equal',adjustable='box')
    # Two-dimensional Gaussian reference contours. Correlated block errors.
    w,u=np.linalg.eigh(V)
    ang=np.degrees(np.arctan2(*u[:,1][::-1]))
    for f,col in [(5.991,'#e6f2f2'),(2.296,'#b6dfdc')]:
        a.add_patch(Ellipse(xy,2*np.sqrt(w[1]*f),2*np.sqrt(w[0]*f),angle=ang,fc=col,ec=teal,lw=.78,alpha=.94))
    a.scatter([0],[0],s=85,c=ink,marker='*',ec=white,lw=.5,zorder=5)
    a.scatter(*xy,s=27,c=teal,edgecolor=white,lw=.6,zorder=4)
    a.scatter(*xy2,s=28,marker='+',c=rust,lw=1.1,zorder=5)
    a.annotate('Target',(0,0),(-2.37,1.83),color=ink,size=8.3,arrowprops=dict(arrowstyle='-',lw=.6,color=ink))
    for j,name,dx,dy in [(1,'3.17″ SE',3.93,-3.51),(2,'3.53″ N',3.85,3.32)]:
        x,y=field.loc[j,['E','N']]
        a.scatter(x,y,s=32,fc='white',ec=rust,lw=1.15,zorder=5)
        a.annotate(name,(x,y),(dx,dy),size=8.1,color=rust,arrowprops=dict(arrowstyle='-',color=rust,lw=.6))
    a.set(xlim=(4.55,-4.55),ylim=(-4.15,4.15),xticks=[4,2,0,-2,-4],yticks=[-4,-2,0,2,4],
          xlabel='East (arcsec)',ylabel='North (arcsec)')
    headline(a,'Sky position','All nine visits')
    z=pd.read_csv(C/'summary_0.csv')
    z=z[(z['mode']=='motion')&(z.kind=='all')&(z.ctl==False)]
    for ix,(rule,y) in enumerate([('psf4',0.),('core',1.),('outer',2.),('wide',3.)]):
        for star,off,col in [(0,-.13,teal),(1,.13,rust)]:
            d=z[(z.rule==rule)&(z.star==star)].iloc[0]
            b.errorbar(d.joint_dep,y+off,xerr=d.joint_se,fmt='o' if star==0 else 's',c=col,lw=1.2,ms=5.2,capsize=2,mec=white,mew=.6)
    b.axvline(0,color=dim,lw=.7)
    b.set(xlim=(-360,1720),ylim=(3.65,-.65),yticks=[0,1,2,3],yticklabels=['Four PRFs','Core','Outer','Wide'],
          xticks=[0,500,1000,1500],xlabel='Apparent depth (ppm)')
    headline(b,'Aperture test','62.6″ pair')
    b.text(.715,.94,'Target',transform=b.transAxes,color=teal,va='center',size=8.1,weight='bold')
    b.text(.04,.078,'Neighbor',transform=b.transAxes,color=rust,va='center',size=8.1,weight='bold')
    finish(fig,'location')
def contrasts():
    # The two plotted quantities are flux ratios relative to different
    # primary stars. Curves in the left panel are profiled, not marginal.
    fits=pd.read_csv(C/'lco/zs_joint.csv')
    fits=fits[(fits.geometry=='adjusted')&(fits.omit=='none')].set_index('mode')
    model=pd.read_csv(C/'colours/dwarfs.csv').set_index(['star','case'])
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.42),gridspec_kw={'width_ratios':[1.03,1.]})
    fig.subplots_adjust(left=.082,right=.984,top=.852,bottom=.245,wspace=.44)
    axis(a)
    a.axvspan(0,model.loc[('ref_neighbor','broad'),'max_z'],color=pale,zorder=-3)
    x=np.linspace(0,1760,71)
    for i in [1,3,2]:
        r=fits.loc[i]
        a.plot(x,r.north_at_zero+x*r.slope,lw=1.65 if i==2 else .84,
               color=teal if i==2 else dim,ls='-' if i==2 else '--')
        a.scatter(r.other,r.north,s=31 if i==2 else 16,edgecolor=white,lw=.5,
                  color=teal if i==2 else dim,zorder=5)
    a.axhline(1704.1,color=rust,lw=1.)
    a.text(30,1770,'1,704 ppm required',color=rust,fontsize=8.2,va='bottom')
    a.set(ylim=(0,2130),xlim=(0,1760),xticks=[0,500,1000,1500],
          xlabel='Reference neighbor (ppm)',yticks=[0,500,1000,1500,2000])
    headline(a,'Northern source','red flux, ppm')
    axis(b,'x')
    b.axvline(1284,lw=1.15,color=rust,zorder=3)
    b.axvspan(1284-131,1284+135,color=gold,zorder=-4)
    for i,(key,tag) in enumerate([('mean','Mean'),('broad','Broad'),('severe','Severe')]):
        value=model.loc[('north',key),'max_binary_eclipse']
        b.barh(i,value,height=.48,color=teal if i<2 else dim)
        b.text(value-45,i,f'{value:,.0f}',va='center',ha='right',size=8.4,color=white,weight='bold')
    b.set(yticks=[0,1,2],yticklabels=['Mean','Broad','Severe'],ylim=(2.55,-.63),xlim=(0,1590),
          xticks=[0,500,1000,1500],xlabel='Maximum eclipse depth (ppm)')
    headline(b,'Dwarf pairs','TESS band')
    finish(fig,'contrasts')
if __name__=='__main__':
    choices=dict(folded=folded,epochs=epochs,location=location,phase=phase,contrasts=contrasts)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=D/'reproduced')
    p.add_argument('panels',nargs='*',help=', '.join(choices))
    a=p.parse_args()
    output=a.out
    output.mkdir(parents=True,exist_ok=True)
    for key in a.panels or choices:
        if key not in choices:p.error('unknown panel '+key)
        choices[key]()
        print('Wrote',key+'.svg')
