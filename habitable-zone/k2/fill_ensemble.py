"""Discovery-only common-mode audit of the C5 epoch 2365.22. No network retrieval."""
from pathlib import Path
import gzip,io,json,sys
import numpy as np
import pandas as pd
from astropy.io import fits
from acquire import A,D,sha,sample,LOCK
from block19_catalog import emit,read
from coherent_data import offline
from search import series,CAD
from pdc import PLAN,pdc_sample

HERE=Path('findings/fill_check/verified')
TARGET='211407372'
TC=2365.2088
C=110420
MARKS=[('candidate',2365.2214),('first_five',2365.2088),('brightening',2351.3241),('pointing',2334.884),('earlier_pair',2317.26315)]
PINS={'design/inputs.csv':'eb60ef00d6054bf3d612e82d04ba648e108f2baa8deb3809190b35b6d22e1a80',
    'design/pdc_inputs.csv':'bd99b5144f6348f85edac8d150040055f5927dac0354cfb6ec65c3f7597da6b5',
    'design/sample.csv':'ed249eaec98a2b32fa7f82760beaf0bbb5dae885d72f9810c75e1b26cc862694',
    'findings/depth_stress/sources.csv':'82a3de2070b83b684824b93b0278ebf3105476012fd96a0a8d2601bb54f3a705'}
FITS='b3b027b7b4a1fec89bf6041e6d03a23df20f73ba558c810b15d923d1f6e53858'
LEFT=-2900
N=3700
COLS=np.arange(LEFT,LEFT+N)
MID=-LEFT


def mad(x):return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))


def heads():
    for p,h in PINS.items():assert sha(Path(p).read_bytes())==h,p
    sm=sample()
    a=read(D/'inputs.csv');a=a[a.code.eq(5)&a.rows_withheld.eq(0)].copy()
    b=read(D/'pdc_inputs.csv');b=b[b.code.eq(5)].copy()
    assert len(a)==2531 and len(b)==685 and a.epic.is_unique and b.epic.is_unique
    assert set(b.epic).issubset(a.epic)
    assert set(b.epic).issubset(map(str,pdc_sample()))
    assert all(5 in sm[int(e)].train and 5 not in sm[int(e)].test for e in a.epic)
    s=read(D/'sample.csv')[['epic','ra','dec','mag']]
    a=a.merge(s,on='epic',validate='one_to_one').merge(b[['epic','channel']],on='epic',how='left')
    ra,de=a.loc[a.epic==TARGET,['ra','dec']].to_numpy()[0]
    a['distance_deg']=np.rad2deg(2*np.arcsin(np.sqrt(np.sin(np.deg2rad((a.dec-de)/2))**2+
              np.cos(np.deg2rad(de))*np.cos(np.deg2rad(a.dec))*np.sin(np.deg2rad((a.ra-ra)/2))**2)))
    return a,b.merge(a[['epic','distance_deg','mag']],on='epic',how='left')


def target():
    m=read('findings/depth_stress/sources.csv')
    assert len(m[(m.epic==TARGET)&m.sha256.eq(FITS)])==1
    p=A/'checks'/TARGET/'mast_5.fits'
    b=p.read_bytes()
    assert sha(b)==FITS
    with fits.open(io.BytesIO(b),memmap=False)as h:
        assert int(h[0].header['KEPLERID'])==int(TARGET) and h[0].header['CAMPAIGN']==5 and h[0].header['CHANNEL']==53
        z=h[1].data
        return {k:np.asarray(z[k],dtype=float) for k in z.names}


def product(r,source):
    if source=='sff':
        p=A/'train'/(r.epic+'_c5.txt.gz')
        b=gzip.decompress(p.read_bytes());m=json.loads(p.with_suffix('.json').read_bytes())
        assert m['lock']==LOCK and m['mode']=='train' and m['camp']==5 and str(m['epic'])==r.epic
        assert sha(b)==m['sha256']==r.sha256
        v=series(b)
        return (None if v is None else {'TIME':v[0],'sff':v[1]}),m
    p=A/'pdc'/(r.epic+'_c5.npz')
    b=p.read_bytes();m=json.loads(p.with_suffix('.json').read_bytes())
    assert m['lock']==PLAN and m['camp']==5 and str(m['epic'])==r.epic
    assert sha(b)==m['npz'] and m['sha256']==r.sha256 and m['channel']==r.channel
    with np.load(io.BytesIO(b),allow_pickle=False)as f:
        v={k:np.asarray(f[k],dtype=float) for k in f.files}
    return v,m


def profile(t,y):
    # Interpolate a line from the two sidebands. Missing core samples lower support.
    idx=np.rint((t-TC)/CAD).astype(int)-LEFT
    assert idx.min()>=0 and idx.max()<N and np.all(np.diff(idx)>0)
    a=np.full(N,np.nan);a[idx]=y
    g=np.isfinite(a)
    def slots(start,end):
        # Values at signed offsets start through end inclusive.
        count,total,center=(np.r_[0.,np.cumsum(v)] for v in [g,np.nan_to_num(a),g*COLS])
        lo=np.clip(np.arange(N)+start,0,N);hi=np.clip(np.arange(N)+end+1,0,N)
        n=count[hi]-count[lo];m=np.maximum(n,1.)
        return n,(total[hi]-total[lo])/m,(center[hi]-center[lo])/m
    nl,yl,tl=slots(-9,-4);nr,yr,tr=slots(4,9);nm,ym,tm=slots(-2,2)
    valid=(nl>=3)&(nr>=3)&(nm>=4)
    h=yl+(yr-yl)*(tm-tl)/np.maximum(1.,tr-tl)-ym
    h[~valid]=np.nan
    if sum(valid)<500:return np.full(N,np.nan),h,nm
    sig=mad(h)
    z=(h-np.nanmedian(h))/max(sig,1.e-12)
    return z,h,nm


def summarize(z,rows,kind):
    info=[];curves=[]
    for label,mask in [('all',np.ones(len(rows),bool)),('near_1deg',rows.distance_deg<=1.),
                       ('channel_53',rows.channel==53),('far_3deg',rows.distance_deg>=3.)]:
        sel=(rows.epic!=TARGET)&mask
        m=z[sel.to_numpy()]
        if len(m)<3:continue
        n=np.isfinite(m).sum(axis=0)
        f=pd.DataFrame(dict(kind=kind,subset=label,cadence=C+COLS,tc=TC+COLS*CAD,usable=n))
        f['median_z']=np.nanmedian(m,axis=0)
        for sign,side in [(1,'dip'),(-1,'rise')]:
            for cut in (2,3,5):
                f[side+str(cut)]=np.sum(sign*m>=cut,axis=0)
        excess=(f.dip3-f.rise3)/np.maximum(1,n)
        eligible=(n>=max(3,.60*len(m)))
        for mark,tc in MARKS:
            i=MID+int(round((tc-TC)/CAD))
            for sign,side in [(1,'dip'),(-1,'rise')]:
                u=sign*excess
                piv=f[side+'3']/np.maximum(n,1.)
                ranked=(n>=max(3,.60*len(m)))&(abs(COLS-COLS[i])>=10)
                q=f.iloc[i].to_dict()
                q.update(stars=len(m),mark=mark,direction=side,eligible=bool(eligible[i]),
                         reference=int(ranked.sum()),at_least=int(((piv>=piv[i])&ranked).sum()),
                         excess_at_least=int(((u>=u[i])&ranked).sum()),rate=piv[i],signed_rate=u[i])
                info.append(q)
        curves.append(f)
    return pd.DataFrame(info),pd.concat(curves,ignore_index=True)


def run():
    sys.addaudithook(offline)
    a,b=heads()
    all_info=[];all_curves=[];est=[];checks=[];raw=[]
    for kind,rows in [('sff',a),('pdc',b)]:
        rows=rows.reset_index(drop=True)
        z=np.full((len(rows),N),np.nan,dtype=np.float32)
        for i,r in enumerate(rows.itertuples()):
            v,m=product(r,kind)
            checks.append(dict(epic=r.epic,kind=kind,hash=r.sha256,processed=m.get('npz'),url=m['url']))
            if v is None:continue
            t=v['TIME']
            if kind=='sff':y=v['sff']
            else:
                y=v['PDCSAP_FLUX'].copy()
                y[v['SAP_QUALITY']!=0]=np.nan
                y=(y/np.nanmedian(y)-1.)*1.e6
                for j in np.where(np.abs(t-TC)<.32)[0]:
                    tag=int(np.round((t[j]-TC)/CAD))
                    raw.append(dict(epic=r.epic,channel=r.channel,offset=tag,
                        flag=v['SAP_QUALITY'][j],finite=np.isfinite(y[j]),
                        sap=np.isfinite(v['SAP_FLUX'][j])))
            u=np.isfinite(t)
            score,h,nm=profile(t[u],y[u])
            z[i]=score
            for mark,tc in MARKS:
                j=MID+int(round((tc-TC)/CAD))
                est.append(dict(epic=r.epic,kind=kind,channel=r.channel,mag=r.mag,
                  distance_deg=r.distance_deg,mark=mark,samples=int(nm[j]),z=score[j],depth=h[j]))
        info,curves=summarize(z,rows,kind)
        all_info.append(info);all_curves.append(curves)
        print(kind,info[info.mark.eq('candidate')&info.direction.eq('dip')][['subset','usable','median_z','dip2','dip3','dip5','rise3','eligible','reference','at_least']].round(4).to_string(index=False),flush=True)
    flags=pd.DataFrame(raw)
    f=[]
    for label,sel in [('all',flags),('channel_53',flags[flags.channel==53])]:
        for key,g in sel.groupby('offset'):
            fl=g.flag.to_numpy().astype(int)
            f.append(dict(subset=label,cadence=C+key,offset=key,observed=len(g),n0=(fl==0).sum(),pdc=g.finite.sum(),
              sap=g.sap.sum(),thruster=((fl&1572864)!=0).sum(),dump=((fl&32)!=0).sum(),no_fine=((fl&32768)!=0).sum(),rolling_in=((fl&131072)!=0).sum(),rolling_mask=((fl&262144)!=0).sum()))
    for name,frame in [('tallies',pd.concat(all_info)),('epochs',pd.concat(all_curves)),
                       ('stars',pd.DataFrame(est)),('sources',pd.DataFrame(checks)),('flags',pd.DataFrame(f))]:
        emit(HERE/(name+('.csv.gz' if name in ('epochs','stars','sources') else '.csv')),frame)


if __name__=='__main__':run()
