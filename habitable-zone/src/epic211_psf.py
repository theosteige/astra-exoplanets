"""Matched companion test on the wider original CFHT i-band exposures.

Run the training half of the field definition first. Use even and odd
deterministic folds for checks. No self templates, no reuse of the target
for calibration. Known late-type neighbors are not assumed to be single.
"""
from epic211_wide import *
from scipy.ndimage import maximum_filter,shift,gaussian_filter,map_coordinates,spline_filter
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
import pandas as pd
from functools import lru_cache
CD=np.arange(-15,16)
Y,X=np.meshgrid(CD,CD,indexing='ij')
RAD=np.hypot(X,Y)
GOOD=RAD<=10.5
def stats(p):
    with fits.open(p,memmap=False)as h:
        img=h['ccd03'].data.astype(float)
        head=h['ccd03'].header.copy()
    return img,head
def fit0(img,x,y):
    stamp=img[y-15:y+16,x-15:x+16].copy()
    bg=np.nanmedian(stamp[RAD>=12])
    s=stamp-bg
    w=(s*(s>0))*(RAD<3.8)
    dx=(w*X).sum()/w.sum();dy=(w*Y).sum()/w.sum()
    for _ in range(5):
        w=np.exp(-.5*((X-dx)**2+(Y-dy)**2)/1.32**2)*s
        dx=(w*X).sum()/w.sum();dy=(w*Y).sum()/w.sum()
    rr=np.hypot(X-dx,Y-dy)
    h=(s[rr<7.]).sum()
    width=np.sqrt((w*rr**2).sum()/w.sum())
    peak=s.max()
    return float(dx),float(dy),float(bg),float(h),float(width),float(peak)
def getfield():
    out=[]
    for exp in (955441,955442):
        p=cfht(exp);meta=json.loads((RESULT/f'{exp}.json').read_bytes())
        assert sha(p)==meta['sha256']
        img,head=stats(p)
        y,x=np.where((img==maximum_filter(img,9))&(img>530)&(img<53000))
        good=(x>=43)&(x<img.shape[1]-43)&(y>=21)&(y<img.shape[0]-21)
        x=x[good];y=y[good]
        sep=cKDTree(np.c_[x,y]).query(np.c_[x,y],k=2)[0][:,1]
        x0,y0=meta['origin'];tg=np.hypot(x-x0-272,y-y0-272)<6.
        assert sum(tg)==1
        candid=[]
        for i in range(len(x)):
            dx,dy,bg,h,w,pk=fit0(img,x[i],y[i])
            if not (h>8500 and 1.0<w<1.52 and pk<55000 and abs(dx)<1 and abs(dy)<1 and sep[i]>15):continue
            candid.append(dict(exp=exp,x=x[i],y=y[i],dx=dx,dy=dy,bg=bg,count=h,width=w,peak=pk,
                target=tg[i],sep=sep[i],px=x[i]+dx,py=y[i]+dy))
        u=pd.DataFrame(candid)
        assert sum(u.target)==1
        out.append(u)
    a,b=out
    point=lambda x:x[['px','py']].to_numpy()
    d,j=cKDTree(point(b)).query(point(a)-np.array([118,122]))
    ok=d<3.5
    assert len(set(j[ok]))==sum(ok)
    a=a.loc[ok].reset_index(drop=True);b=b.iloc[j[ok]].reset_index(drop=True)
    assert (a.target==b.target).all()and a.target.sum()==1
    for v in (a,b):
        v['id']=np.arange(len(v))
        v['fold']=[int(hashlib.sha256(('CFHT_EPIC211_'+str(i)).encode()).hexdigest()[:8],16)%3 for i in v.id]
        v.loc[v.target,'fold']=-1
    out=pd.concat([a,b],ignore_index=True)
    put(RESULT/'comparison.csv',out.to_csv(index=False,float_format='%.12g').encode())
    print('Matched',len(a),a.fold.value_counts().to_dict())
    print(a[['x','y','width','peak','fold']].nlargest(8,'peak').round(2).to_string(index=False))
if __name__=='__main__':getfield()
