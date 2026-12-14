"""Differential spectroscopic velocities in empirically independent wavelength chunks.

No absolute RV information. This is a diagnostic on the same four LAMOST
spectra used for the catalogue test, without another instrument likelihood.
"""
from epic211_rv import *
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.special import softmax
# Avoid arm boundaries, severe telluric bands, strong sky lines and H alpha.
REGIONS=[(5140,5540),(5620,5845),(5960,6250),(6375,6525),(6600,6810),
         (6985,7110),(7385,7530),(7770,8090),(8410,8790)]
DV=C*np.log(10)*1.e-4
def spec(h):
    f=fits.getdata(checked('lamost/'+h+'.fits'))[0]
    w,y,iv,m=[np.asarray(f[key][:3908],dtype=float)for key in ('WAVELENGTH','FLUX','IVAR','ORMASK')]
    norm=gaussian_filter1d(y,13.)
    return w,y/np.maximum(norm,1.)-1.,np.maximum(iv,0)*norm**2*(m==0)
def velocity(pix,w,f,iv,ref,riv):
    x=pix.astype(float)
    var=1./np.maximum(iv[pix],1.)+1./np.maximum(riv[pix],1.)
    weight=1./np.sqrt(var+.007**2)
    low,high=int(x.min())-3,int(x.max())+4
    template=CubicSpline(np.arange(low,high),ref[low:high])
    y=f[pix];coord=(x-x.mean())/(x.max()-x.min())
    def loss(d):
        star=template(x-d/DV)
        D=np.column_stack((star,np.ones(len(x)),coord))
        beta=np.linalg.lstsq(weight[:,None]*D,weight*y,rcond=None)[0]
        residual=(y-D@beta)*weight
        return 2.*np.sum(np.sqrt(1.+residual**2)-1.)
    k=minimize_scalar(loss,bounds=(-70.,70.),method='bounded').x
    hess=(loss(k-1.)+loss(k+1.)-2.*loss(k))
    return k,np.sqrt(2./max(1.e-6,hess))
def run():
    d,_,_=get_data()
    data=[spec(i)for i in d.id]
    w=data[0][0]
    assert all(np.array_equal(w,r[0])for r in data)
    coord=np.arange(len(w),dtype=float)
    regions=[]
    for l,r in REGIONS:
        mask=(w>=l)&(w<r)
        for pix in np.array_split(np.where(mask)[0],max(1,int(mask.sum()/68))):
            if len(pix)>32:regions.append(pix)
    print('regions',len(regions),flush=True)
    rows=[]
    for refnum in [1,0,2,3]:
        _,ref,riv=data[refnum]
        for inj in [0.,20.,-20.]if refnum==1 else [0.]:
            for i,(_,f,iv)in enumerate(data):
                if i==refnum:continue
                dx=inj*(d.twin[i]-d.twin[refnum])
                if dx:f=CubicSpline(coord,f)(coord-dx/DV)
                for n,pix in enumerate(regions):
                    p=pix[(iv[pix]>0)&(riv[pix]>0)]
                    if len(p)<32:continue
                    v,err=velocity(p,w,f,iv,ref,riv)
                    rows.append(dict(template=refnum,epoch=i,inject=inj,block=n,lo=w[p[0]],hi=w[p[-1]],
                                     signed=v,formal_se=err,shift=dx))
    r=pd.DataFrame(rows)
    r.to_csv(R/'lamost_chunks.csv',index=False)
    analysis=[]
    rng=np.random.default_rng(20261214)
    for ref in [1,0,2,3]:
        for inj in [0.,20.,-20.]if ref==1 else [0.]:
            for band,mask in [('all',r.lo>0),('red',r.lo>6000),('blue',r.lo<=6000)]:
                a=r[(r.template==ref)&(r.inject==inj)&mask]
                wide=a.pivot(index='block',columns='epoch',values='signed').dropna()
                if len(wide)<3:continue
                wide[ref]=0.;wide=wide.loc[:,list(range(len(d)))]
                vals=wide.values
                # Median per visit for resistance to calibration excursions.
                y=np.median(vals,axis=0)
                res=np.median(vals[rng.integers(len(vals),size=(4096,len(vals)))],axis=1)
                row=dict(reference=ref,injected=inj,region=band,n=len(vals))
                row.update({f'dv_{i}':v for i,v in enumerate(y)})
                row.update({f'boot_se_{i}':v for i,v in enumerate(np.std(res,axis=0))})
                for col in ['sine','twin']:
                    x=d[col].values;x=x-x.mean()
                    q=x/(x@x)
                    row[col]=q@y;row[col+'_block_se']=np.std(res@q)
                    row[col+'_se_with_floor3']=np.hypot(row[col+'_block_se'],3*np.linalg.norm(q))
                analysis.append(row)
    s=pd.DataFrame(analysis)
    s.to_csv(R/'lamost_relative.csv',index=False)
    print(s[['reference','injected','region','n','sine','twin','twin_block_se','twin_se_with_floor3']].round(2).to_string(index=False))
if __name__=='__main__':run()

