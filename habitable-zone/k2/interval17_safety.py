"""Offline tests on synthetic records only. No real light curves or download requests."""
from interval17_data import *
from interval17_decide import both
from interval17_score import shape
from interval17_plan import expected,models
from interval17_guard import *
from interval17_quality import test
from interval17_freeze import storage,KEYS
from interval17_access import prefix,acquire_one
from types import SimpleNamespace as NS
import tempfile
def make(q,sg=1):
    t=np.arange(q.nominal_start+.5,q.nominal_end-.5,CAD)
    f=np.random.default_rng(q.epic).normal(0.,q.depth*.27,len(t))
    tc=expected(q,[0.])[0];h=shape(t[None,:]-tc[:,None],q.duration).sum(axis=0)*q.depth
    return NS(epic=q.epic,c=17,t=t,flags=np.zeros(len(t),int),f=sg*(f-h),s=sg*(f-.89*h),marks=np.array([]),reset=np.array([]),meta={'usable':True})
def fits_mock():
    e=299999999;t=3347.8+np.arange(2991)*CAD
    q=np.arange(len(t),dtype=np.int32)%9*131072
    def hdu(cols,name):
        a=fits.PrimaryHDU();a.header['KEPLERID']=e;a.header['CAMPAIGN']=17;a.header['CHANNEL']=12
        b=fits.BinTableHDU.from_columns(cols,name=name)
        b.header['BJDREFI']=2454833;b.header['TIMESYS']='TDB'
        f=io.BytesIO();fits.HDUList([a,b]).writeto(f)
        return f.getvalue()
    t0=fits.Column(name='TIME',format='D',array=t)
    m=hdu([t0,fits.Column(name='SAP_QUALITY',format='J',array=q),
        fits.Column(name='DISCARDED',format='E',array=np.zeros(len(t)))],'LIGHTCURVE')
    f=hdu([t0,fits.Column(name='FCOR',format='D',array=np.ones(len(t))),fits.Column(name='QUALITY',format='J',array=q)],'ARRAYS')
    s=('BJD - 2454833, Corrected Flux\n'+''.join('%.11f,1.,\n'%x for x in t)).encode()
    p,_=extract_status(m,e);a=unpack(e,dict(projection=p,FCOR=prefix(f),K2SFF=s))
    assert a.meta['matched']==len(t)and 'DISCARDED'not in np.load(io.BytesIO(p)).files
    for z in [m[:2880],f]:
        try:extract_status(z,e)
        except (ValueError,KeyError):continue
        raise ValueError('Malformed mission file accepted')
def guard():
    test();fits_mock();n=0
    spent=authorized()
    for e in list(spent)+list(TARGET)+list(NEVER)+list({k for k,c in POSITIVES}):
        for k in KEYS+('PDC','SAP','TPF','RV','external'):
            try:acquire_one(e,k)
            except RuntimeError:n+=1
            else:raise RuntimeError('No release before confirmation')
            if e in TARGET and k in KEYS:continue
            try:storage(e,k)
            except RuntimeError:n+=1
            else:raise RuntimeError('No access to other files')
    print('Denied',n,'prohibited calls')
    with tempfile.TemporaryDirectory()as base:
        p=Path(base);empty={e:None for e in TARGET}
        for sg in (1,-1):
            a={e:make(q,sg)for e,q in models().items()}
            for _ in range(2):
                v=both(a,p/str(sg));h=both(empty,p/'empty')
                for e in TARGET:
                    assert h[str(e)]['verdict']=='product_or_coverage_failure'
                    assert v[str(e)]['verdict']==('exploratory_recurrence' if sg==1 else 'brightening_alert')
    print('Artificial signed and empty adjudication cases reproduced.')
if __name__=='__main__':guard()
