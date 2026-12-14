"""Isolated TIME and SAP_QUALITY projection on a K2 mission light-curve file.

No table object or general column accessor is provided for this product. Read
only the two strided columns after parsing FITS headers. Discard the source
payload after its hash is recorded. The local product is a two-array archive.
"""
import io,re
import numpy as np
from astropy.io import fits
def header(b,start):
    for i in range(start,len(b)-79,80):
        if b[i:i+8]==b'END     ':
            end=((i+80+2879)//2880)*2880
            return fits.Header.fromstring(b[start:end].decode('ascii')),end
    raise ValueError('Missing FITS header terminator')
def extract_status(b,e,c):
    if c not in (5,6):raise ValueError("Discovery status only")
    a,j=header(b,0)
    if not (a['SIMPLE']and a['NAXIS']==0 and int(a['KEPLERID'])==e and int(a['CAMPAIGN'])==c):raise ValueError('Wrong K2 identifier')
    h,p=header(b,j)
    if not (h['XTENSION']=='BINTABLE'and h['EXTNAME']=='LIGHTCURVE'and int(h['BJDREFI'])==2454833 and h['TIMESYS']=='TDB'):
        raise ValueError('Unexpected K2 time header')
    n,width=int(h['NAXIS2']),int(h['NAXIS1'])
    if not (500<n<5000 and p+n*width<=len(b)):raise ValueError('Invalid table size')
    offset=0;selected={}
    sizes=dict(A=1,B=1,I=2,J=4,K=8,E=4,D=8,L=1,C=8,M=16)
    for k in range(1,int(h['TFIELDS'])+1):
        dtype=h['TFORM'+str(k)].strip()
        m=re.fullmatch(r'(\d*)([ABIJKECDML])',dtype)
        if not m:raise ValueError('Unexpected K2 table format')
        repeat=int(m.group(1)or 1);code=m.group(2)
        name=h['TTYPE'+str(k)].strip()
        if name in ('TIME','SAP_QUALITY'):
            if name in selected or repeat!=1 or h.get('TSCAL'+str(k),1.)!=1. or h.get('TZERO'+str(k),0.)!=0.:
                raise ValueError('Scaled, repeated or duplicate status field')
            selected[name]=(code,p+offset)
        offset+=repeat*sizes[code]
    if offset!=width or set(selected)!={'TIME','SAP_QUALITY'}:raise ValueError('Wrong status layout')
    (kt,ot),(kq,oq)=selected['TIME'],selected['SAP_QUALITY']
    if (kt,kq)!=('D','J'):raise ValueError('Unexpected status types')
    # Hard-coded status columns. No other data can be selected by argument.
    times=np.ndarray((n,),dtype='>f8',buffer=b,offset=ot,strides=(width,)).astype('<f8')
    flags=np.ndarray((n,),dtype='>i4',buffer=b,offset=oq,strides=(width,)).astype('<i4')
    result=io.BytesIO()
    np.savez_compressed(result,TIME=times,SAP_QUALITY=flags)
    return result.getvalue(),dict(n=n,channel=int(a['CHANNEL']),row_size=width,fields=['TIME','SAP_QUALITY'])
def read_status(b):
    with np.load(io.BytesIO(b),allow_pickle=False)as z:
        if set(z.files)!={'TIME','SAP_QUALITY'}:raise ValueError('Projection contains unexpected fields')
        t=z['TIME'].astype(float);q=z['SAP_QUALITY'].astype(int)
    good=np.isfinite(t)
    if len(t)!=len(q)or sum(good)<500 or not np.all(np.diff(t[good])>0):raise ValueError('Unexpected quality timestamps')
    return t[good],q[good]
def test():
    # Invariant under arbitrary changes to synthetic, discarded fields.
    target=211000000;times=2305.+.02043348*np.arange(3100)
    flag=np.arange(3100,dtype=int)%7*131072
    check=[]
    for value in (1.,-170.,np.nan):
        h=fits.PrimaryHDU()
        h.header['KEPLERID']=target;h.header['CAMPAIGN']=5;h.header['CHANNEL']=14
        q=fits.BinTableHDU.from_columns([fits.Column(name='TIME',format='D',array=times),
          fits.Column(name='IGNORE',format='E',array=np.full(len(times),value)),
          fits.Column(name='SAP_QUALITY',format='J',array=flag),
          fits.Column(name='IGNORE2',format='E',array=np.full(len(times),value))],name='LIGHTCURVE')
        q.header['TIMESYS']='TDB';q.header['BJDREFI']=2454833
        buf=io.BytesIO();fits.HDUList([h,q]).writeto(buf)
        b,_=extract_status(buf.getvalue(),target,5)
        t,v=read_status(b)
        assert np.array_equal(t,times)and np.array_equal(v,flag);check.append(b)
        try:extract_status(buf.getvalue(),target+1,5)
        except ValueError:pass
        else:raise RuntimeError('Rejected label check failed')
    for invalid in (6,16,17,18):
        try:extract_status(buf.getvalue(),target,invalid)
        except ValueError:pass
        else:raise RuntimeError('Rejected campaign test failed')
    assert len(set(check))==1
    print('Synthetic status projection isolated both required fields.')
if __name__=='__main__':test()
