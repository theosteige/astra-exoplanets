"""Local Sinistro counts. No K2 time series."""
import epic211_lco_images as a
from epic211_lco_plan import *
from scipy.spatial import cKDTree
Y,X=np.mgrid[-36:37,-36:37].astype(float)
RD=np.hypot(X,Y)
A=np.stack([np.ones_like(X),X/30,Y/30],axis=-1)
RADS=np.arange(8,26,2)
STAT=D/'field.csv'
CEN=np.array([130.344,18.934])
def field():
    src=RAW/'optical/field/GaiaSource_1021_001_001.parquet'
    assert sha(src)=='da2b52c582a135cce49cbc1347b25d10c70dd5ac9880a24d040388a44ad28cb5'
    g=pd.read_parquet(src,columns='source_id ra dec pmra pmdec phot_g_mean_mag bp_rp'.split())
    g=g[(g.ra-CEN[0]).abs().lt(.31)&(g.dec-CEN[1]).abs().lt(.31)&(g.phot_g_mean_mag<21)].sort_values('source_id')
    g['a18']=g.ra+g.pmra.fillna(0)*.60/3.6e6/np.cos(np.radians(g.dec))
    g['d18']=g.dec+g.pmdec.fillna(0)*.60/3.6e6
    put(STAT,g[['source_id','a18','d18','phot_g_mean_mag','bp_rp']].to_csv(index=False).encode())
def stamp(id,phase,proof=None):
    row,g=a.allocation(id,phase,proof)
    entry=json.loads((D/('retrieval_'+phase)/f'{id}.json').read_bytes())
    f=EXT/phase/f'{id}.npz'
    assert entry['phase']==phase and entry['proof']==proof
    with np.load(f,allow_pickle=False)as b:v=dict(b)
    assert a.digest(v)==entry['ordhash']
    st=g.set_index('source_id').loc[v['sid']].reset_index()
    xy=v['xy'];h=entry['header']
    assert abs((pd.to_datetime(h['DATE-OBS'],utc=True)-pd.to_datetime(row.DATE_OBS,utc=True)).total_seconds())<.05
    st['x']=xy[:,0];st['y']=xy[:,1]
    return st,v,h
def fitmask(st,field):
    G=st[['a18','d18']].to_numpy()
    fold=np.array([3600*np.cos(np.radians(CEN[1])),3600])
    W=np.c_[np.ones(len(G)),(G-CEN)*fold]
    J=np.linalg.lstsq(W,st[['x','y']].to_numpy(),rcond=None)[0][1:]
    assert np.abs(np.linalg.det(J))>5.9
    coords=field[['a18','d18']].to_numpy()*fold
    ftre=cKDTree(coords)
    masks=[]
    for i,u in enumerate(st.itertuples()):
        p=G[i]*fold
        pick=ftre.query_ball_point(p,25.);dots=[]
        for idx in pick:
            if int(field.source_id.iloc[idx])==u.source_id:continue
            d=(coords[idx]-p)@J+(np.array([u.x,u.y])+.5)%1-.5
            dots.append([d[0],d[1],np.clip(20-1.6*(field.phot_g_mean_mag.iloc[idx]-15.),10.,31.)])
        masks.append(dots)
    return masks
def sky(data,valid):
    good=valid.copy();b=np.zeros(3)
    for k in range(4):
        if good.sum()<300:return np.nan,None,np.nan,0
        if k==0:b[0]=np.median(data[good])
        else:b=np.linalg.lstsq(A[good],data[good],rcond=None)[0]
        zz=data-A@b
        s=max(1.,1.4826*np.median(np.abs(zz[good])))
        good=valid&(np.abs(zz)<3.2*s)
    return b[0],zz,s,int(good.sum())
def cent(q,xy):
    u,v=(xy+.5)%1-.5
    for j in range(5):
        rad2=(X-u)**2+(Y-v)**2
        ww=np.exp(-rad2/(2*9.**2))*(rad2<19**2)*q
        den=ww.sum()
        if den<=0:break
        dx=np.sum(ww*(X-u))/den;dy=np.sum(ww*(Y-v))/den
        u+=np.clip(dx,-2.,2.);v+=np.clip(dy,-2.,2.)
    return u,v
def phot(q,u,v,mask,scatter,nsky,gain,fw):
    rr=np.hypot(X-u,Y-v)
    qq=np.nan_to_num(q);result={}
    var0=scatter**2
    for name,r in [(str(k),k)for k in RADS]+[('f',np.clip(3.8*fw,12.,24.)),('g',np.clip(3.1*fw,10.,22.))]:
        w=np.clip(r+.5-rr,0,1)
        F=(w*qq).sum()
        var=(w**2*(var0+np.maximum(0.,qq)/gain)).sum()+var0*w.sum()**2/max(nsky,1)
        result['a'+name]=F
        result['n'+name]=np.sqrt(var)
        result['b'+name]=int((mask&(w>0)).sum())
    b0=(rr<18)
    f=(qq*b0).sum()
    u2=np.sum(qq*b0*(X-u)**2)/max(f,1.)
    v2=np.sum(qq*b0*(Y-v)**2)/max(f,1.)
    uv=np.sum(qq*b0*(Y-v)*(X-u))/max(f,1.)
    result.update(width=np.sqrt(max(0.,u2+v2)),e1=(u2-v2)/max(1.,u2+v2),e2=2*uv/max(1.,u2+v2))
    return result
def frame(id,phase='train',proof=None,which=('fit','science')):
    st,v,h=stamp(id,phase,proof)
    masks=fitmask(st,pd.read_csv(STAT))
    records=[]
    for i,w in enumerate(st.itertuples()):
        if w.role not in which:continue
        data=v['data'][i].astype(float)
        m=(v['bpm'][i]!=0)|~np.isfinite(data)|(data>.8*h['SATURATE'])
        outer=(RD>=25)&(RD<35)&~m
        for dx,dy,r in masks[i]:outer&=((X-dx)**2+(Y-dy)**2>r**2)
        sky0,q,sig,n=sky(data,outer)
        rec=dict(id=id,sid=w.source_id,role=w.role,x=w.x,y=w.y,guard=w.guard,sep=w.sep,mag=w.phot_g_mean_mag,c=w.bp_rp,
             maxpix=np.nanmax(data[RD<20]),fw=h['L1FWHM'],air=h['AIRMASS'],sky=sky0,sky_n=n,sky_rms=sig,neigh=len(masks[i]))
        if n>0:
            u,z=cent(np.nan_to_num(q),v['xy'][i])
            rec.update(dx=u-(w.x-round(w.x)),dy=z-(w.y-round(w.y)))
            rec.update(phot(q,u,z,m,sig,n,h['GAIN'],h['L1FWHM']))
        records.append(rec)
    return pd.DataFrame(records)
def run(phase='train',proof=None,which=('fit','science')):
    reg,_=verify()
    t=reg.loc[reg.role==phase]
    q=pd.concat([frame(n,phase,proof,which) for n in t.id],ignore_index=True)
    return q.merge(t[['id','bkjd','DATE_OBS','INSTRUME']],on='id',how='left',validate='many_to_one')
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='field':field()
    elif sys.argv[1]=='fit':
        y=run()
        EXT.mkdir(exist_ok=True,parents=True)
        y.to_csv(EXT/'train_counts.csv.gz',index=False)
        print(y.shape)
    else:raise ValueError('expected field or fit')
