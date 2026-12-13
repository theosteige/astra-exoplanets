"""Public LCO public science images. Download only rows needed from remote FPACK images.

Use the original FITS header, tile descriptors and protected byte ranges, so the
original row numbers (and hence subtractive dithering) are preserved. Verify
against a complete image before using any cut-outs. Never cache ephemeral URLs.
"""
from tic425_lco import *
from urllib.parse import urlparse
import io,hashlib,traceback
F=LOC.parent/'public_lco';F.mkdir(parents=True,exist_ok=True)
BASE='https://archive-api.lco.global/frames/'
def science():
    z=pd.DataFrame(json.loads(gzip.decompress((LOC/'lco_science.json.gz').read_bytes()))['frames'])
    return z[(z.exposure_time>12)&(z.primary_optical_element=='zs')].sort_values('observation_date')
def headers(ind):
    res=F/(str(ind)+'_seeing.json')
    if not res.exists():
        a=ses().get(BASE+str(ind)+'/headers/',timeout=(10,35))
        a.raise_for_status();d=a.json()['data']
        fields=['L1FWHM','L1SKYBRT','L1SKYMAG','L1PHOTOM','L1MEAN','L1MEDIAN','L1SIGMA','L1ZP','L1ZPERR','L1MOON','L1STATUS','DATE-OBS','EXPTIME','FILTER','AIRMASS','SATURATE','GAIN','RDNOISE','L1LEVEL','CRVAL1','CRVAL2','CCDSTEMP']
        out={k:d.get(k)for k in fields};out['id']=int(ind)
        save(res,json.dumps(out).encode())
        time.sleep(.75)
    return json.loads(res.read_bytes())
def gather(n=14):
    z=science()
    rows=[]
    for (day,inst),d in z.groupby(['observation_day','instrument_id']):
        print(day,inst,len(d),flush=True)
        for i in np.unique(np.rint(np.linspace(0,len(d)-1,min(n,len(d)))).astype(int)):
            try:rows.append(dict(day=day,inst=inst,**headers(d.id.iloc[i])))
            except Exception as e:print('header',type(e).__name__,flush=True)
    x=pd.DataFrame(rows)
    x.to_csv(OUT/'seeing.csv',index=False)
    print(x.groupby(['day','inst']).L1FWHM.agg(['min','median','max']).round(3),flush=True)
    print(x.nsmallest(5,'L1FWHM')[['id','day','inst','L1FWHM','AIRMASS','L1MEAN','EXPTIME']].to_string(index=False))
if __name__=='__main__' and 'headers' in sys.argv:gather()

def get_part(url,lo,hi):
    r=ses().get(url,headers={'Range':f'bytes={lo}-{hi-1}'},timeout=(12,55))
    assert r.status_code==206 and len(r.content)==hi-lo and r.headers['Content-Range'].startswith(f'bytes {lo}-{hi-1}/')
    return r.content
def crop(ind,check=False):
    out=F/f'{ind}_images.npz'
    if out.exists() and not check:return
    guard()
    d=ses().get(BASE+str(ind)+'/',timeout=(12,32)).json()
    assert d['id']==ind and d['reduction_level']==91
    u=d['url'];assert urlparse(u).scheme=='https'
    head=get_part(u,0,196608)
    fb=io.BytesIO(head)
    h0=fits.Header.fromfile(fb);h=fits.Header.fromfile(fb)
    spos=fb.tell();ptr=spos+h['NAXIS1']*h['NAXIS2']
    assert h['ZTILE1']==h['ZNAXIS1']==h['NAXIS2']==4096 and h['ZTILE2']==1 and h['TTYPE1']=='COMPRESSED_DATA'
    pos=np.frombuffer(head,dtype='>i4',count=4096*(h['NAXIS1']//4),offset=spos).reshape(4096,-1)
    coords=np.stack([pos[:,0:2],pos[:,2:4]],axis=1)
    assert ptr<=len(head)
    end=2880*((ptr+h['PCOUNT']+2879)//2880)
    bb=io.BytesIO();bb.write(head);bb.seek(end-1);bb.write(b'\0');bb.seek(0)
    hd=fits.open(bb,memmap=False);header=hd[1].header
    w=WCS(header).celestial
    field=sky().copy()
    dt=Time(header['DATE-OBS']).jyear-field.ref_epoch
    x,y=w.world_to_pixel_values(field.ra+dt*field.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(field.dec))),field.dec+dt*field.pmdec.fillna(0.)/3.6e6)
    select=[0,134,1518]
    xb=np.rint(x[select]).astype(int);yb=np.rint(y[select]).astype(int)
    assert min(min(xb),min(yb),4095-max(xb),4095-max(yb))>R
    bands=[]
    for v in sorted(yb):
        if bands and bands[-1][1]+25>v-R:bands[-1][1]=v+R+1
        else:bands.append([v-R,v+R+1])
    spans=[]
    for low,high in bands:
        spansxy=coords[low:high].reshape(-1,2);spansxy=spansxy[spansxy[:,0]>0].astype(int)
        lo=int(spansxy[:,1].min()+ptr);hi=int(spansxy.sum(axis=1).max()+ptr)
        part=get_part(u,lo,hi)
        bb.seek(lo);bb.write(part)
        spans.append((lo,hi,sha(part)))
    def get(v):return np.stack([v[i-R:i+R+1,j-R:j+R+1]for j,i in zip(xb,yb)])
    image=get(hd[1].section)
    assert np.isfinite(image).mean()>.995
    meta=dict(id=int(ind),file=d['filename'],head_digest=sha(head),sections=spans,day=d['observation_day'],inst=d['instrument_id'],time=d['observation_date'],
              select=select,xy=[[float(x[j]),float(y[j])]for j in select],scale=SCALE,read=header['RDNOISE'],gain=header['GAIN'],seeing=header['L1FWHM'],
              air=header['AIRMASS'],sat=header['SATURATE'],api=BASE+str(ind)+'/',retrieved=time.time())
    if check:
        b=ses().get(u,timeout=(15,125)).content
        with fits.open(io.BytesIO(b),memmap=False)as whole:
            allim=get(whole[1].data)
            np.testing.assert_array_equal(image,allim)
            meta['full_file_sha']=sha(b)
            print('verified',ind,image.shape,len(b),flush=True)
        del b
    outio=io.BytesIO()
    np.savez_compressed(outio,im=image,centers=np.c_[x[select]-xb,y[select]-yb],dx=x[:240]-x[0],dy=y[:240]-y[0])
    meta['extracted']=sha(outio.getvalue())
    save(out.with_suffix('.json'),json.dumps(meta,indent=1).encode()); save(out,outio.getvalue())
    print('cropped',ind,meta['inst'],round(meta['seeing'],3),np.max(image,axis=(1,2)).astype(int).tolist(),flush=True)
def collect(n=6):
    z=pd.read_csv(OUT/'seeing.csv')
    for k,g in z[z.L1FWHM.between(.55,2.4)].groupby(['day','inst']):
        for i in g.nsmallest(n,'L1FWHM').id:
            try:crop(int(i))
            except requests.RequestException as e:print(i,type(e).__name__,flush=True)
            except Exception:traceback.print_exc()
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag=='get':collect()
        if tag=='check':crop(43922807,True)

