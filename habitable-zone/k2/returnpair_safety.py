"""Synthetic file and access checks. No target products are opened."""
from returnpair_test import *
from anchored_model import trapezoid
from search import phase
from returnpair_register import ROOT
from returnpair_quality import test
from returnpair_score import compact,shape
def mock(v):
    e=299999999;p=19.7
    t=3261.59+np.arange(3871)*CAD;f0=shape(phase(t,p,3267.),.077,.13)
    rng=np.random.default_rng(67897)
    q=np.zeros(len(t),np.int32)
    q[250:260]=OPT;q[1300:1550]=MASK
    flux=1.e4*(1.-.002*f0+rng.normal(0.,.00022,len(t)))
    def make(columns,name):
        h=fits.PrimaryHDU()
        h.header['KEPLERID']=e;h.header['CAMPAIGN']=16;h.header['CHANNEL']=5
        w=fits.BinTableHDU.from_columns(columns,name=name)
        w.header['BJDREFI']=2454833;w.header['TIMESYS']='TDB'
        out=io.BytesIO();fits.HDUList([h,w]).writeto(out)
        return out.getvalue()
    fc=prefix(make([fits.Column(name='TIME',format='D',array=t),fits.Column(name='FCOR',format='D',array=flux),
         fits.Column(name='QUALITY',format='J',array=np.zeros(len(t),np.int32))],'ARRAYS'))
    standard=make([fits.Column(name='TIME',format='D',array=t),fits.Column(name='IGNORE',format='E',array=np.ones(len(t))*v),
              fits.Column(name='SAP_QUALITY',format='J',array=q)],'LIGHTCURVE')
    status,_=extract_status(standard,e)
    text=b'BJD - 2454833, Corrected Flux\n'+b''.join(('%.11f, %.11f,\n'%(x,y)).encode()for x,y in zip(t,flux))
    out=unpack(e,dict(FCOR=fc,STATUS=status,K2SFF=text))
    assert np.array_equal(out[1],q)
    groups=out[0]
    post=np.tile([3267.,p,.077,.13,2000.],(64,1))
    a=score(groups,q,post,flag_times=out[2]);original=evaluate(a)
    reverse={key:(tt,-yy,rr)for key,(tt,yy,rr)in groups.items()}
    b=score(reverse,q,post,flag_times=out[2]);flipped=evaluate(b)
    assert original['outcome']=='absolute_recovery' and flipped['outcome']=='negative_control_alert'
    for x,y in zip(original['rows'],flipped['rows'][::-1]):
        for k in ('phase_z','phase_rank','family_rank','phase_ratio','sff_z','n','drop_event','drop_point','local_z','log_main','log_even','log_odd','recovered'):
            assert np.allclose(x[k],y[k],rtol=1.e-7,atol=1.e-7)
    return encode(dict(a=a,b=b))
def main():
    test()
    z=mock(-1.)
    assert z==mock(1.e6)
    for e in EPICS:
        for key in SOURCES:
            try:obtain(e,key,False)
            except RuntimeError as a:assert str(a)=='Unallocated'
            else:raise RuntimeError('Pre-release guard failed')
    print('2 x 3 reads blocked before use. Both signs symmetrical on synthetic data.',sha(z))
if __name__=='__main__':main()
