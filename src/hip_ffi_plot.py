"""Figure for the supplementary full-frame photometry and rapid guide-star changes."""
from hip_research_plots import *
base=R/'cutouts'
def extract():
    from hip_groundcheck import shape,BODIES
    allpts=[];g=[]
    for s in (30,97,107,108):
        a=pd.read_csv(base/f'column_event_{s}.csv')
        a=a.rename(columns={'phase':'hours'})
        a=a[abs(a.hours)<6.51]
        j=np.floor(3.*a.hours).astype(int)
        z=a.groupby(j).agg(hours=('hours','mean'),y=('flat','mean'),count=('flat','size'),s=('err','median')).reset_index(drop=True)
        z['err']=z.s/np.sqrt(z['count'])
        g.append(z.assign(sec=s))
        allpts.append(a[['sec','hours','flat','err','depth']])
    pd.concat(allpts).to_csv(D/'ffi.csv',index=False)
    pd.concat(g).to_csv(D/'ffi_bin.csv',index=False)
    x=np.linspace(-6.5,6.5,801)
    h=shape(x/24.+BODIES['outer'][1],'outer',exp=200)
    pd.DataFrame(dict(hours=x,model=-811.*h)).to_csv(D/'ffi_template.csv',index=False)
    c=pd.read_csv(base/'pointing_controls.csv')
    sub=c[((c.sec==107)&c.h.between(-3.7,-1.8))|((c.sec==108)&c.h.between(2.8,4.70))]
    sub.to_csv(D/'ffi_rapid.csv',index=False)
    v=pd.read_csv(base/'secondary_decompose.csv')
    v[v.run=='column_pld25_both_mask_outer'].to_csv(D/'ffi_warning.csv',index=False)
def show():
    b=pd.read_csv(D/'ffi_bin.csv');z=pd.read_csv(D/'ffi_template.csv')
    h=pd.read_csv(D/'ffi_rapid.csv');a=pd.read_csv(D/'ffi.csv')
    f=plt.figure(figsize=(9.15,7.85))
    headline(f,'TESS     /     FULL-FRAME IMAGES','HIP 8152     •     40.7534 days','Four dips remain after correcting for pointing changes',.962,.908)
    line(f,.039,.865,.963,.865)
    for i,s in enumerate((30,97,107,108)):
        row,col=divmod(i,2)
        x=.105+col*.456;y=.654-.215*row;w=.396
        ax=f.add_axes([x,y,w,.153]);prep(ax)
        v=a[a.sec==s];u=b[b.sec==s]
        ax.set(xlim=(-6.5,6.5),ylim=(-2.10,1.32),yticks=[-2,-1,0,1],xticks=[-6,-3,0,3,6])
        ax.axhline(0,color='#ced8df',lw=.75)
        if s==30:
            ax.axvspan(-6.5,v.hours.min(),color=SHADE,zorder=-4)
            ax.text(-4.13,-.90,'No data',color=MUTED,size=9.6,ha='center')
        ax.plot(v.hours,v.flat/1000.,'o',mew=0,ms=2.7,c='#b7c4cf',alpha=.64)
        ax.errorbar(u.hours,u.y/1000.,yerr=u.err/1000.,fmt='o',ms=4.,mew=.5,mec='white',c=TEAL,ecolor=TEAL,elinewidth=.85)
        ax.plot(z.hours,z.model/1000.,c=INK,lw=1.7)
        ax.tick_params(labelleft=not col)
        label(f,x,y+.176,'Sector '+str(s),10.5,TEAL,True)
        label(f,x+w,y+.176,'600 s exposures' if s==30 else '200 s exposures',9.5,MUTED,False,'right')
    label(f,.030,.624,'Flux change  (parts per thousand)',9.4,MUTED,False,'center',rotation=90)
    label(f,.531,.376,'Hours from predicted midpoint',10,MUTED,False,'center')
    line(f,.039,.341,.963,.341)
    label(f,.039,.301,'The largest rapid losses also appear in nearby stars',14.4,INK,font=SERIF)
    for i,s in enumerate([107,108]):
        x=.105+.456*i;y=.108;w=.396
        ax=f.add_axes([x,y,w,.133]);prep(ax)
        r=h[h.sec==s]
        ax.set(ylim=(-6.30,2.52),xlim=((-3.7,-1.8) if not i else (2.8,4.70)),yticks=[-6,-4,-2,0,2])
        ax.set_xticks([-3.6,-3.2,-2.8,-2.4,-2.] if not i else [3.,3.4,3.8,4.2,4.6])
        ax.tick_params(labelleft=not i)
        ax.plot(r.h,r.exc_raw20/1000.,'o-',lw=1.05,c=COPPER,ms=3.25,mew=.2,mec='white')
        ax.plot(r.h,r.mean_ppm/1000.,'o-',lw=1.8,c=BLUE,ms=3.35,mew=.3,mec='white')
        label(f,x,y+.155,'Sector '+str(s),10.1,INK,True)
        label(f,x+w,y+.155,str(int(r.peers.iloc[0]))+' comparison stars',9.4,MUTED,False,'right')
    label(f,.030,.174,'Rapid change  (ppt)',9.,MUTED,False,'center',rotation=90)
    label(f,.531,.052,'Hours from predicted midpoint',10,MUTED,False,'center')
    for x,c,txt in [(.18,COPPER,'Small aperture on HIP 8152'),(.53,BLUE,'Comparison stars on the same detector')]:
        line(f,x,.013,x+.027,.013,c=c,lw=2.25)
        label(f,x+.036,.013,txt,9.2,INK)
    out(f,'fullframe')
if __name__=='__main__':
    if 'extract' in sys.argv:extract()
    show()
