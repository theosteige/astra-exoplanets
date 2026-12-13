"""SPOC co-trending basis vectors for the four candidate windows."""
from hip_control_stacks import *
CB=IN/'cbv'
CB.mkdir(exist_ok=True)
def fetch(sec,fast):
    h=header(sec);file=h['file'];loc=f'{file[4:8]}/{file[8:11]}/{h["CAMERA"]}-{h["CCD"]}'
    name=file.replace(f'{HIP:016}',f'{h["CAMERA"]}-{h["CCD"]}').replace('s_lc.fits','a_fast-cbv.fits' if fast else 's_cbv.fits')
    fn=CB/name
    if not fn.exists():
        v=document('https://archive.stsci.edu/missions/tess/ffi/s'+f'{sec:04d}/'+loc+'/'+name,fn,lambda x:x[:6]==b'SIMPLE' and len(x)%2880==0)
    else:v=fn.read_bytes()
    with fits.open(io.BytesIO(v)) as z:
        status={x.name:fitscheck(x,v) for x in z if 'CHECKSUM' in x.header}
        if not all(status.values()):print('nonchecking HDUs',[(k,z[k].header['CHECKSUM']) for k,s in status.items() if not s],flush=True)
        assert all(status[x.name] for x in z[:3])
        print(fn.name,len(v),[(x.name,len(x.data) if x.data is not None else 0) for x in z],flush=True)
        if sec==30 and not fast:print(z[1].columns.names,flush=True)
    return fn
def run():
    for sec,fast in [(30,False),(97,True),(107,False),(108,False),(97,False),(107,True),(108,True)]:fetch(sec,fast)
if __name__=='__main__':run()

