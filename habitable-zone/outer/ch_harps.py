"""Supplementary reader for five already registered HARPS visits.
The main Phase 3 product is SCIENCE.SPECTRUM. Obtain CCF headers via its associated products.
"""
from ch_rvread import check,R,save,T,read,requests,sha,row,put,encode,analyze,now,io,fits
from astropy.io.votable import parse_single_table
import tarfile,sys,json,numpy as np
def ancillary(v):
    if v['role']!='additional' or v['archive']!='HARPS' or int(v['tic'])!=T:raise ValueError('allocation')
    ident='ivo://eso.org/ID?'+v['id']
    r=requests.get('https://archive.eso.org/datalink/links?ID='+ident,timeout=(10,35));r.raise_for_status()
    z=parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
    f=z[(z.ID==ident)&(z.eso_category=='ANCILLARY.HARPSTAR')]
    if len(f)!=1:raise ValueError('missing HARPSTAR association')
    a=f.iloc[0];url=str(a.access_url)
    if not url.startswith('https://dataportal.eso.org/')or int(a.content_length)>5.e7:raise ValueError('unexpected link')
    for n in (1048575,52428799):
        x=requests.get(url,headers={'Range':f'bytes=0-{n}'},timeout=(12,80));x.raise_for_status();b=x.content
        if not x.status_code==206 and len(b)!=int(a.content_length):raise IOError('length')
        paired={}
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:')as tf:
            while True:
                try:m=tf.next()
                except (IOError,tarfile.TarError):break
                if m is None:break
                if not m.isfile()or not m.name.endswith('_A.fits')or m.size>2000000 or m.offset_data+m.size>len(b):continue
                if '_ccf_'not in m.name and '_bis_'not in m.name:continue
                data=tf.extractfile(m).read()
                with fits.open(io.BytesIO(data),memmap=False)as hd:
                    h=hd[0].header
                    if 'ESO DRS CCF RVC'not in h:continue
                    if abs(float(h['MJD-OBS'])-float(v['mjd_start']))>.0001:raise ValueError('HARPS MJD mismatch')
                    if abs(float(h['ESO DRS BJD'])-2400000.5-float(v['mjd_start']))>.025:raise ValueError('BJD mismatch')
                    if hd[0].verify_checksum()==0:raise ValueError('checksum')
                    if hd[0].verify_datasum()==0 and str(h.get('DATASUM','')).strip()!='0':raise ValueError('datasum')
                    k=h['ESO DRS CCF MASK'];d=paired.setdefault(k,{})
                    d['bis'if '_bis_' in m.name else 'ccf']=(h,sha(data),m.name)
                    if len(d)<2:continue
                    u,vh=d['ccf'][0],d['bis'][0]
                    for key in ['ESO DRS BJD','MJD-OBS','ESO DRS CCF RVC','ESO DRS CCF MASK']:
                        if u[key]!=vh[key]:raise ValueError(key+' differs')
                    err=1000.*float(vh.get('ESO DRS CCF NOISE',u.get('ESO DRS CCF NOISE',np.nan)))
                    if not 0.<err<100.:raise ValueError('uncertainty '+str(err))
                    obs=row(T,'HARPS',v['id'],u['ESO DRS BJD'],1000.*u['ESO DRS CCF RVC'],err,'ESO_HARPS',d['ccf'][1],url)
                    meta=dict(ccf=d['ccf'][1],bis=d['bis'][1],id=v['id'],mask=k,ccf_file=d['ccf'][2],bis_file=d['bis'][2],mjd=u['MJD-OBS'])
                    return obs,meta
    raise ValueError('no complete matching CCF/BIS pair')
def go(code):
    check(code);start=now();out=R/'out'
    if (out/'new_harps.json').exists():raise FileExistsError('preserve results')
    rows=[];meta=[];failed=[]
    for v in read(R/'exposures.csv'):
        if v['role']!='additional':continue
        try:
            a,b=ancillary(v);rows.append(a);meta.append(b)
            print('ok',v['id'],b['mask'],round(a['err'],3),flush=True)
        except Exception as err:
            failed.append(dict(id=v['id'],error=type(err).__name__,message=str(err)[:105]))
            print(failed[-1],flush=True)
    viz=list(read(out/'vizier.csv'));joint=analyze(T,viz+rows,'ESPRESSO_PLUS_NEW_HARPS')if rows else None
    if rows:save('out/new_harps.csv',rows)
    put(out/'new_harps.json',encode(dict(code=code,begin=start,utc=now(),meta=meta,failed=failed,joint=joint)))
    if joint:print(joint['models']['base'])
if __name__=='__main__':go(sys.argv[1])
