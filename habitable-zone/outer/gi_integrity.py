"""Raw HDU verification for public SPOC FITS without a separate DATASUM.

The original verification required individual DATASUMs, which SPOC can omit.
Without a DATASUM, reserialization by a FITS reader can change the header.
Use the exact raw HDU bytes and verify the full 32-bit end-around sum.
The sealed GI access checks and original product list are unchanged.
"""
import gi_fetch
from gi_fetch import *
def whole(b,h):
    d=h.fileinfo();start=d['hdrLoc'];end=d['datLoc']+d['datSpan']
    if 'CHECKSUM'not in h.header or start%2880 or end%2880 or end>len(b)or end<=start:raise ValueError('incomplete or unsigned HDU')
    a=int(np.frombuffer(b[start:end],dtype='>u4').sum(dtype='u8'))
    while a>>32:a=(a&0xffffffff)+(a>>32)
    if a!=0xffffffff:raise ValueError('FITS checksum')
    return end
def verified_read(q):
    if q['role']!='discovery':raise ValueError('withheld')
    if not hasattr(thread,'gi'):thread.gi=requests.Session()
    u=q['archive_url'];errors=[]
    alt=u.replace('https://stpubdata.s3.amazonaws.com/tess/public/tid/','https://archive.stsci.edu/missions/tess/tid/')
    for i,url in enumerate([u,alt,u]):
        if i:time.sleep(1.7*i)
        try:
            r=thread.gi.get(url,timeout=(8,60));r.raise_for_status();b=r.content
            if len(b)>8_000_000 or len(b)%2880:raise ValueError('unexpected archive size')
            ds=digest(b)
            if q['archive_sha256']and ds!=q['archive_sha256']:raise ValueError('prior archive mismatch')
            with fits.open(io.BytesIO(b),memmap=False)as hdu:
                end=0
                for h in hdu:
                    if h.fileinfo()['hdrLoc']!=end:raise ValueError('missing block')
                    end=whole(b,h)
                if end!=len(b)or len(hdu)<2:raise ValueError('truncated HDU')
                primary=hdu[0].header
                if str(primary['TICID'])!=q['tic']or int(primary['SECTOR'])!=int(q['sector']):raise ValueError('identity')
                h=hdu[1].header
                if h['BJDREFI']!=2457000 or h['TIMESYS'].upper()!='TDB'or abs(float(h['TIMEDEL'])*86400.-120.)>.02:raise ValueError('timebase')
                a=normalize(*[hdu[1].data[c]for c in ('TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY')])
                return a,ds,float(h.get('CROWDSAP',primary.get('CROWDSAP',1.))),url
        except (ValueError,OSError,KeyError,requests.RequestException) as e:errors.append(type(e).__name__+' '+str(e)[:79])
    raise ValueError(' | '.join(errors))
def start(code,remote=False):
    gi_fetch.archive=verified_read
    gi_fetch.run(code,remote=remote)
if __name__=='__main__':start(sys.argv[1])
