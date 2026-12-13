"""Registration and profile checks of public POSS2/UK Schmidt plates of WT813.
No sensitivity in magnitudes is inferred from plate-density images.
"""
from tic197_archive import *
from hip_oldsky import propagate,skypos,affinee,map_coordinates,cKDTree
import warnings
from astropy.wcs import FITSFixedWarning
warnings.simplefilter('ignore',FITSFixedWarning)
tab=pd.read_csv(G/'197591675_scene.csv.gz')
def star(year,sid=AID):
    one=tab.loc[tab.source_id==sid];assert len(one)==1
    return propagate(one,year)[0]
def register(file):
    raw=ARC/file
    h=fits.getheader(raw);a=fits.getdata(raw).astype(float);w=WCS(h,naxis=2)
    scale=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600.
    when=h.get('EPOCH')or Time(h['DATE-OBS'][:10]).jyear
    g=tab.phot_g_mean_mag.values
    p=propagate(tab,when);rawpos=w.all_world2pix(p,0)
    sep=cKDTree(rawpos).query(rawpos,k=2)[0][:,-1]*scale
    use=((rawpos>18.)&(rawpos<np.array(a.shape)[::-1]-18.)).all(1)&(g>11)&(g<17.5)&(sep>10.)
    mini=np.arange(-10,11);v,u=np.meshgrid(mini,mini)
    xy=[];initial=[]
    for x,y in rawpos[use]:
        xx=(u+round(x)).astype(int);yy=(v+round(y)).astype(int)
        im=a[yy,xx]
        d=np.hypot(xx-x,yy-y)*scale
        bg=np.median(im[(d>6.)&(d<10.)])
        sig=1.4826*np.median(abs(im[(d>6.)&(d<10.)]-bg))
        v0=np.maximum(im-bg-max(sig*2.5,200.),0.)
        v0[d>5.]=0.
        if (v0>0.).sum()<3:continue
        xy.append([np.average(arr,weights=v0**1.5)for arr in [xx,yy]])
        initial.append([x,y])
    trans,ok,sig=affinee(np.array(initial),np.array(xy))
    return a,when,w,trans,scale,ok.sum(),sig*scale,h
def assess(file):
    a,ep,w,trans,scale,n,scatter,h=register(file)
    t=np.arange(-32.,32.1,.25);east,north=np.meshgrid(-t,t)
    ax,de=star(2026.60)
    coords=np.c_[ax+east.ravel()/np.cos(np.deg2rad(de))/3600.,de+north.ravel()/3600.]
    pts=trans(w.all_world2pix(coords,0))
    m=map_coordinates(a,pts[:,::-1].T,order=1).reshape(east.shape)
    p=np.array([star(epoch,s)for epoch in (ep,2026.60) for s in [AID,BID]])
    ab=skypos(p[:,0],p[:,1],ax,de);sep=np.linalg.norm(ab[0])
    d0=np.hypot(east-ab[0,0],north-ab[0,1]);d1=np.hypot(east-ab[1,0],north-ab[1,1])
    bkg=np.median(m[np.minimum(d0,d1)>17.])
    core=np.median(m[d0<1.65])
    # The secondary is a real star in the annulus around A, exclude its
    # immediate neighborhood along with the new position from the reference.
    psi=np.arctan2(north-ab[0,1],east-ab[0,0])
    theta=np.arctan2(-ab[0,1],-ab[0,0])
    def wrap(r):return np.arctan2(np.sin(r),np.cos(r))
    sector=(d1>5.2)&(abs(wrap(psi-theta))*sep>2.75)&(abs(d0-sep)<.60)
    at=np.median(m[np.hypot(east,north)<.60])
    sigma=np.std(m[sector]);smed=np.median(m[sector])
    ann=(smed-bkg)/(core-bkg)
    tag=Path(file).stem
    np.savez_compressed(REG/(tag+'.npz'),t=t,im=m,centers=ab,background=bkg,core=core,year=ep)
    return dict(survey=tag,plate=h['PLATEID'],year=ep,nreg=n,error_as=scatter,scale=scale,shift_as=sep,sky=bkg,
       core=core,at=at,angle_median=smed,angle_sd=sigma,wing=ann,fraction=(at-bkg)/(core-bkg),contrast=(at-smed)/(core-bkg))
def skyimages():
    t=pd.read_csv(ARC/'skymapper_siap.csv')
    v=t[(t.band.isin(['g','r','i','z','u','v']))&(t.exptime<100.)].copy()
    rows=[]
    for _,row in v.iterrows():
        sid=str(row.unique_image_id)
        assert re.fullmatch('[0-9-]+',sid)
        path=ARC/f'sm_{sid}.fits'
        assert row.get_fits.startswith('https://api.skymapper.nci.org.au/public/siap/')
        try:
            img=document(row.get_fits,path,lambda b:b.startswith(b'SIMPLE'))
            f=fits.open(io.BytesIO(img))
            h=f[0].header;m=f[0].data
            w=WCS(h,naxis=2);year=Time(row.mjd_obs,format='mjd').jyear
            coords=[star(year,s)for s in [AID,BID]]
            pos=w.all_world2pix(np.array(coords),0)
            y,x=np.indices(m.shape);sc=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600.
            r={'band':row.band,'file':path.name,'epoch':year,'exp':row.exptime,'scale':sc,'seeing':h.get('SEEING'),'sky':np.nanmedian(m)}
            for label,(xx,yy) in zip('AB',pos):
                dist=np.hypot(x-xx,y-yy)*sc
                r['max'+label]=np.nanmax(m[dist<2.])
                r['finite'+label]=np.isfinite(m[dist<2.]).all()
                r['near'+label]=np.nanmean(m[dist<1.5])-np.nanmedian(m)
            rows.append(r)
        except Exception as ex:print('skip',sid,repr(ex)[:150])
        time.sleep(.4)
    pd.DataFrame(rows).to_csv(REG/'skymapper.csv',index=False)
if __name__=='__main__':
    a=pd.DataFrame([assess(k)for k in ['DSS1.fits','poss2ukstu_blue.fits','poss2ukstu_ir.fits','poss2ukstu_red.fits']])
    print(a.round(3).to_string(index=False))
    a.to_csv(REG/'plates.csv',index=False)
    if 'sky'in sys.argv:skyimages()
