"""Second SkyMapper extraction for the 2020 epoch. Larger comparison ensemble.

This test follows the initial aperture ratios. Isolated TIC 425561469
and 425561258 passed. The star j=152 has a bright neighbor 11" away
and produced discrepant ratios. Widen the field to independent references.
"""
from tic425_skyphot import *
from urllib.parse import urlencode
import requests,hashlib,datetime
from httpdata import save,sha
import gaia
wide=A/'wide';wide.mkdir(exist_ok=True)
def raw():
    a=pd.read_csv(A/'skymapper_siap.csv')
    z=pd.read_csv(P/'times.csv')
    b=a[a.band.isin(list('riz'))&(a.exptime<60.)&(abs(z.hours)>4.)]
    b=pd.concat([a[abs(z.hours)<1.5],b],ignore_index=True)
    c=0
    for r in b.itertuples():
        tag=r.unique_image_id
        assert re.fullmatch('[0-9-]+',tag)
        f=wide/f'sm_{tag}.fits'
        if f.is_file():continue
        u=r.get_fits.replace('0.045,0.045','0.11,0.11')
        assert u.startswith('https://api.skymapper.nci.org.au/public/siap/')and (u!=r.get_fits)
        try:
            resp=requests.get(u,timeout=(15,70))
            if resp.status_code==429:break
            resp.raise_for_status()
            x=resp.content
            assert x.startswith(b'SIMPLE')
            with fits.open(io.BytesIO(x))as g:
                h=g[0].header
                assert min(g[0].data.shape)>290, str(g[0].data.shape)
                assert abs(h['EXPTIME']-r.exptime)<.1
                assert abs(h['MJD-OBS']-r.mjd_obs)*86400<20., str(h['MJD-OBS'])
            save(f,x);save(f.with_suffix('.fits.json'),json.dumps(dict(url=u,sha256=sha(x),
                bytes=len(x),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2).encode())
            print(r.band,tag,len(x),flush=True);c=0
        except Exception as e:
            c+=1;print('failed',tag,str(e)[:110],flush=True)
        if c>=3:break
        time.sleep(1.5)
def stars():
    return gaia.query("SELECT source_id,ra,dec,pmra,pmdec,ref_epoch,phot_g_mean_mag,bp_rp,phot_variable_flag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',286.073115744,-32.354282196,0.082)) and phot_g_mean_mag<20",'skywide425')
if __name__=='__main__':
    if 'raw'in sys.argv:raw()
    if 'stars'in sys.argv:print(stars().shape)
@lru_cache()
def wcats():
    z=stars()
    s=sources().iloc[[0,135,141,152,310,5]]
    ids=dict(zip(s.source_id,s.index))
    z['key']=[ids.get(j,10000+i) for i,j in enumerate(z.source_id)]
    assert len(set(z.key))==len(z)
    z=z.sort_values('key').reset_index(drop=True)
    return z
def phot(file):
    z=wcats().copy()
    q=frames().set_index('file').loc[file]
    h=fits.getheader(wide/file);m=fits.getdata(wide/file).astype(float)
    w=WCS(h,naxis=2)
    t=q.epoch-z.ref_epoch
    p=z.dec+t*z.pmdec.fillna(0.)/3600000.
    x=z.ra+t*z.pmra.fillna(0.)/(3600000.*np.cos(np.deg2rad(p)))
    xy=w.all_world2pix(np.c_[x,p],0)
    mag=z.phot_g_mean_mag.values
    a=SimpleNamespace(data=m,xy=xy,sc=q.scale,qa=q.qa,sky=np.nanmedian(m),sd=mad_std(m[np.isfinite(m)]),mag=mag,sat=q.sat,
            file=file,band=q.band,hours=q.hours,epoch=q.epoch,when='event'if abs(q.hours)<1.6 else 'base')
    keep=np.where((xy[:,0]>22)&(xy[:,0]<m.shape[1]-23)&(xy[:,1]>22)&(xy[:,1]<m.shape[0]-23)&(mag<16.3))[0]
    rows=[]
    for j in keep:
        dr=np.linalg.norm(xy-xy[j],axis=1)*a.sc
        co={f'crowd{d}':(10.**(-.4*(mag-mag[j])))[(dr<d)&(dr>0.)].sum() for d in [8,11,15]}
        if co['crowd8']>.4:continue
        if z.key[j]==0 and not q.validA:continue
        if z.key[j]==135 and not q.validB:continue
        core=shell(a,j,0.,2.,False)[2]
        if len(core)<42:continue
        fit=estimate(a,j)
        if fit is None or np.hypot(fit.ux,fit.uy)>1.6:continue
        a.xy[j]=xy[j]+[fit.ux,fit.uy]
        g=dict(key=z.key[j],id=z.source_id[j],file=file,band=q.band,when=a.when,epoch=q.epoch,g=mag[j],c=z.bp_rp[j],var=z.phot_variable_flag[j],
              fw=fit.fw*a.sc,amp=fit.amp,rms=fit.rms,ux=fit.ux,uy=fit.uy,**co)
        for d in [3.5,4.5,5.,6.,7.,9.]:
            val,err=ap(a,j,d)
            if np.isfinite(val+err)and val>0:rows.append(dict(**g,rad=d,flux=val,err=err))
        a.xy[j]-=[fit.ux,fit.uy]
    return pd.DataFrame(rows)
def run_phot():
    rows=[]
    for f in sorted(wide.glob('sm_*.fits')):
        if f.name not in frames().file.to_list():continue
        row=phot(f.name);rows.append(row)
        print(f.name,len(row),flush=True)
    z=pd.concat(rows,ignore_index=True)
    z.to_csv(P/'wide_phot.csv',index=False)
def inference():
    a=pd.read_csv(P/'wide_phot.csv',dtype={'id':str})
    # The candidate may be mildly variable. No light curve of one of
    # the two bright stars informs the reference zero point.
    out=[];byref=[]
    for (d,b),z in a.groupby(['rad','band']):
        on=z[z.when=='event']
        off=z[z.when=='base']
        for key in [0,135,141,152,310]:
            x=on[on.key==key]
            if len(x)!=1:continue
            y=off[off.key==key].set_index('file')
            scale=x.flux.iloc[0]/y.flux
            for label,maxc,rmax,limit in [('isolated',.03,11,15.9),('many',.12,11,15.9),('bright',.15,11,15.),('strict',.04,15,15.9)]:
                keep=on[(on['crowd'+str(rmax)]<maxc)&(on.g<limit)&(on['var']=='NON_VARIABLE')&(on.key!=key)]
                ids=keep.key.to_numpy();refs=[]
                if len(ids)<2:continue
                for j in ids:
                    series=off[off.key==j].set_index('file')
                    val=on[on.key==j].flux.iloc[0]
                    change=(1.-scale*series.flux/val).dropna()
                    if len(change)<3:continue
                    md=dict(key=key,rad=d,band=b,label=label,j=j,dates=len(change),ref=on[on.key==j].id.iloc[0],
                       depth=change.median(),std=change.std(),low=change.min(),high=change.max())
                    byref.append(md);refs.append(change.rename(str(j)))
                if len(refs)<2:continue
                c=pd.concat(refs,axis=1)
                m=c[c.notna().sum(axis=1)>=2]
                depth=m.median(axis=1)
                refmean=c.median(axis=0)
                if len(depth)<3:continue
                out.append(dict(key=key,rad=d,band=b,label=label,nref=len(refs),nbase=len(depth),depth=depth.median(),
                     frame_sd=depth.std(),ifmean=depth.mean(),refmed=refmean.median(),ref_sd=refmean.std(),ref_mad=mad_std(refmean),
                     low=depth.min(),high=depth.max()))
    z=pd.DataFrame(out);z.to_csv(P/'wide_control.csv',index=False);pd.DataFrame(byref).to_csv(P/'wide_refs.csv',index=False)
    print(z.query('rad==5 and label in ("isolated","many") and key in [0,135,141]')[['band','key','label','nref','nbase','depth','frame_sd','ref_mad','low','high']].round(4).to_string(index=False))
if __name__=='__main__':
    if 'phot'in sys.argv:run_phot()
    if 'compare'in sys.argv:inference()
