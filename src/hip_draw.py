"""Publication figures from the saved measurements. No new inference in this file."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib import colors,ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.font_manager import fontManager
from pathlib import Path
from datetime import datetime
import sys
R=Path('results/hip8152')
D=R/'figdata'
F=Path('figures/hip8152')
F.mkdir(parents=True,exist_ok=True)
INK='#14283c';MUTED='#536479';FADE='#8191a1';GRID='#dbe3e9';SHADE='#eef2f5';TEAL='#006c75';AQUA='#64adb1';BLUE='#25589f';BLUE2='#78a2d3';COPPER='#ad4522';GOLD='#c47819';WASH='#ddf2f0'
FONTS=set(f.name for f in fontManager.ttflist)
SANS='Arial' if 'Arial' in FONTS else 'DejaVu Sans'
SERIF='Georgia' if 'Georgia' in FONTS else 'DejaVu Serif'
MONO='Menlo' if 'Menlo' in FONTS else 'DejaVu Sans Mono'
plt.rcParams.update({'font.family':SANS,'font.size':10,'axes.titlesize':12,'axes.labelsize':10,
    'axes.linewidth':.7,'axes.edgecolor':GRID,'axes.labelcolor':MUTED,'text.color':INK,
    'axes.spines.right':False,'axes.spines.top':False,'xtick.color':MUTED,'ytick.color':MUTED,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.7,'ytick.major.width':.7,
    'xtick.labelsize':9,'ytick.labelsize':9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'path',
    'lines.linewidth':1.4,'lines.solid_capstyle':'round','axes.unicode_minus':True,'savefig.facecolor':'white'})
def label(fig,x,y,txt,size=10,color=INK,bold=False,ha='left',font=SANS,**kw):
    return fig.text(x,y,txt,size=size,color=color,fontfamily=font,fontweight='bold' if bold else 'normal',ha=ha,va='center',**kw)
def line(f,x0,y0,x1,y1,c=GRID,lw=.8,**opt):
    f.add_artist(Line2D([x0,x1],[y0,y1],transform=f.transFigure,lw=lw,c=c,**opt))
def out(f,key):
    f.savefig(F/(key+'.pdf'),metadata={'Title':'HIP 8152   /   '+key,'CreationDate':None,'ModDate':None})
    f.savefig(F/(key+'.png'),dpi=240)
    f.savefig(F/(key+'_small.png'),dpi=105)
    plt.close(f)
def gaps(ax,m,lim,separation=.35):
    t=m.hours.to_numpy()
    t=np.r_[-lim,t[(t>=-lim)&(t<=lim)],lim]
    a,b=t[:-1],t[1:]
    for x,y in zip(a,b):
        if y-x>separation:ax.axvspan(x,y,fc=SHADE,lw=0,zorder=-5)
def lcax(ax,a,z,b,sec,lim=6.6,alltrace=False):
    stack=sec==0
    m=a if stack else a[a.sec==sec]
    h=z[z.sec==sec];j=b[b.sec==sec]
    ax.set(xlim=(-lim,lim),ylim=(-1550,820) if not stack else (-1330,645))
    ax.set_xticks(range(-6,7,2))
    ax.set_yticks([-1000,0] if not stack else [-1000,-500,0,500])
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v,pos:f'{v:,.0f}'.replace('-','−')))
    if not stack:gaps(ax,m,lim)
    for y in ax.get_yticks():ax.axhline(y,color=GRID if y else '#bac8d1',lw=.58 if y else .8,zorder=-4)
    ax.axvline(0.,color='#ced8df',lw=.65,dashes=(2,3),zorder=-3)
    if stack:
        for pos in [-2.987,2.987]:ax.axvline(pos,c='#c8b4a9',lw=.7,dashes=(3,3),zorder=-3)
    if alltrace:
        ax.scatter(m.hours,m.flux,color=FADE,s=1.8,alpha=.25,edgecolors='none')
    ax.fill_between(h.hours,h.lo,h.hi,color='#f2dad0',lw=0,zorder=0,alpha=.93)
    ax.plot(h.hours,h.pred,c=COPPER,lw=(2 if stack else 1.5),zorder=1)
    col=TEAL if sec!=97 else BLUE
    ec=AQUA if sec!=97 else BLUE2
    ax.errorbar(j.hours,j.flux,yerr=j.sigma,fmt='o',ms=4.15 if stack else 4.,mfc=col,mec='white',mew=.5,
                elinewidth=.86,ecolor=ec,capsize=0,zorder=3)
    ax.tick_params(axis='y',length=0,pad=5,labelsize=8.7)
    if not stack:
        ax.tick_params(axis='x',length=0,labelbottom=False)
    ax.spines['left'].set_visible(False)
def passages():
    a=pd.read_csv(D/'lightcurve.csv');z=pd.read_csv(D/'models.csv')
    b=pd.read_csv(D/'binned_30.csv')
    p=pd.read_csv(D/'passages.csv')
    f=plt.figure(figsize=(9,8.8))
    left,right=.055,.955
    label(f,left,.962,'HIP 8152    /    TIC 164767175',10,TEAL,True)
    label(f,right,.962,'TESS     •     2020–2026',9.5,MUTED,True,'right')
    label(f,left,.911,'Four partial transits on a 40.75-day cycle',20.5,INK,font=SERIF)
    label(f,left,.865,'Change in brightness in parts per million (ppm)',10,MUTED)
    line(f,.571,.865,.604,.865,COPPER,1.8)
    label(f,.615,.865,'Shared fit',9.5,MUTED)
    f.add_artist(Rectangle((.756,.857),.025,.016,fc=SHADE,ec=GRID,lw=.6,transform=f.transFigure))
    label(f,.791,.865,'Gap over 21 min',9.5,MUTED)
    line(f,left,.836,right,.836)
    x0=.305
    for i,v in enumerate(p.itertuples()):
        y0=.713-i*.125
        col=TEAL if v.sec!=97 else BLUE
        label(f,left,y0+.089,datetime.fromisoformat(v.date).strftime('%d %b %Y').lstrip('0'),11.8,INK,True)
        name=f'Sector {int(v.sec)}'
        label(f,left,y0+.06,name+('   •   20 s' if v.sec==97 else '   •   2 min'),9.8,col,True)
        label(f,left,y0+.031,f'{v.coverage:.0%} sampled',9.4,MUTED)
        ax=f.add_axes([x0,y0,right-x0,.116])
        lcax(ax,a,z,b,v.sec)
    line(f,left,.311,right,.311,GRID)
    label(f,left,.253,'All four',13,INK,True)
    label(f,left,.219,'16 min bins',9.8,TEAL,True)
    label(f,left,.184,'811 ± 56 ppm',10.5,INK,True)
    label(f,left,.160,'Fitted central depth',9.1,MUTED)
    ax=f.add_axes([x0,.129,right-x0,.155])
    lcax(ax,a,z,pd.read_csv(D/'binned_16.csv'),0)
    ax.set_xlabel('Hours from predicted mid-transit',labelpad=4)
    line(f,left,.066,right,.066)
    label(f,left,.045,'Points show 30 min averages per visit with formal 1σ errors. Each visit has its own linear baseline. The shaded fit spans 68%.',8.65,MUTED)
    label(f,left,.023,'The initial search used sectors 30, 107 and 108. Sector 97 tests that prediction with 20 s data. This is a planet candidate.',8.65,MUTED)
    out(f,'transits')
if __name__=='__main__':passages()
