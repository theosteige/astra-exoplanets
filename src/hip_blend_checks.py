"""Fixed Doppler tracks on other wavelengths, Earth-velocity and program controls."""
from hip_blends import *
from functools import lru_cache
import hip_blends as impl
impl.arrays=lru_cache(None)(impl.arrays)
RED=[(6850,7040),(7130,7400),(7550,7750)]
BANDS={'red':dict(wmin=6800,wmax=7890,avoid=RED),'red_more':dict(wmin=6800,wmax=7890,avoid=[(7550,7720),(6860,6940)]),'violet':dict(wmin=4000,wmax=4600),
       'discovery':dict(),'blue':dict(wmin=4600.,wmax=5300.),'green':dict(wmin=5300.,wmax=5900.),'orange':dict(wmin=5900.,wmax=6800.)}
def probes():
    B=metadata().berv.values - V0
    return dict(two=track(-40.,26.,2.),double_comp=track(-40.,-26.,2.),one=track(24.,-84.,1.),earth=B,
                double_alt=track(-39.,24.,2.),earth_m3=B-3,earth_p3=B+3)
def contributions_direct(obj,label,vv,save=False):
    # Continuous interpolation at each trial shift. Independent of the gridded Gram calculation.
    host=obj.host;w=obj.timeweight
    full,star,info=reference(label,obj.wave)
    dv=np.arange(len(star),dtype='f8')
    f=CubicSpline(dv,star)
    rows=[];total=np.zeros((2,len(w)))
    for i,(sel,X) in enumerate(obj.parts):
        T=f(dv[sel][None,:]-vv[:,None]/VPIX)*np.sqrt(obj.pixweight[sel])[None,:]
        M=blockproj(T,X)
        M-=np.average(M,axis=0,weights=w)
        u=np.sum(obj.residual[:,sel]*M,axis=1)*w
        norm2=np.sum(M*M,axis=1)*w
        rows.append((np.mean(obj.wave[sel]),np.sum(u),np.sum(norm2)))
        total+=np.vstack([u,norm2])
    q=pd.DataFrame(rows,columns=['wave','dot','norm2'])
    return q,total
def reduced_tracks(obj,label,paths):
    # At fixed velocities, keep only needed columns to evaluate quadratic forms.
    full,star,info=reference(label,obj.wave)
    c=np.zeros((len(TIME),len(GRID)))
    G=np.zeros((len(GRID),len(GRID)))
    inds,_=linear_index(paths)
    idx=np.unique(np.r_[inds.ravel(),inds.ravel()+1])
    lags=np.rint(GRID[idx]/VPIX).astype(int)
    for part,X in obj.parts:
        j=np.arange(part.start,part.stop)
        B=blockproj(star[j[None,:]-lags[:,None]]*np.sqrt(obj.pixweight[part][None,:]),X)
        c[:,idx]+=obj.residual[:,part]@B.T
        G[np.ix_(idx,idx)]+=B@B.T
    return c,G,info
def fixed(obj,label,band,full=False):
    tab=probes()
    tr=np.array(list(tab.values()))
    w=obj.timeweight
    if full:
        c,G,info=correlate_templates(obj,label,masked_registration=True)
        np.savez_compressed(BD/(f'{band}_{label}.npz'),c=c,G=G,w=w,grid=GRID)
    else:c,G,info=reduced_tracks(obj,label,tr)
    den=design_power(G,tr,w)
    d=contributions(c,tr,w)
    rows=[]
    for k,(name,vel) in enumerate(tab.items()):
        s=np.sqrt(den[k]);per=d[k]/s
        near=abs(vel+V0-metadata().berv.values)<7.
        rows.append(dict(band=band,template=label,track=name,z=per.sum(),amp=per.sum()/s*1e6,sigma=1e6/s,
                         hcluster=np.linalg.norm(per)*1.e6/s,near=per[near].sum(),far=per[~near].sum(),peak=per.max(),low=per.min(),
                         support=sum(np.sum(obj.pixweight[j]>0) for j,_ in obj.parts)))
    z=pd.DataFrame(rows)
    z.to_csv(BD/f'check_{band}_{label}.csv',index=False)
    print(label,band,*[str(round(x,2)) for x in z.z[:5]],'ppm',int(z.amp.iloc[0]),int(z.sigma.iloc[0]),'npix',z.support.iloc[0],flush=True)
    return z
def check(bands):
    for band in bands:
        obj=preproc(**BANDS[band])
        for label in ['GJ887','GJ699','HD20794','GJ9827','HD22496','HD40307']:
            g=fixed(obj,label,band,label in ['GJ887','HD20794'])
            if band in ('red','discovery') and label=='GJ887':
                for name in ['two','one']:
                    q,exp=contributions_direct(obj,label,probes()[name])
                    q.to_csv(BD/f'orders_{band}_{name}.csv',index=False)
                    s=q.norm2.sum()**.5
                    print('direct',band,name,'z',round(q['dot'].sum()/s,2),'cluster',round(np.linalg.norm(q['dot'])/s,2),'peak',round(q['dot'].max()/s,2),'ppm',round(q['dot'].sum()/s**2*1e6,2),flush=True)
    z=pd.concat([pd.read_csv(p) for p in sorted(BD.glob('check_*.csv'))],ignore_index=True)
    z.to_csv(DV/'moving_fixed.csv',index=False)
if __name__=='__main__':check(sys.argv[1:] or BANDS)

