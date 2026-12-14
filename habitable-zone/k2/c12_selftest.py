"""Offline tests of the registered sampler, serialization and bytewise censoring."""
import numpy as np
import sys
from acquire_ext import screen
from c12_archive import partition_response,serialize,LOCK,training,adjudicate,CAD,pin
from c12_predictive import A,B,TREF,forecasts,measure,fixed
from coherent_data import offline
from search import series
from block19_kernel import shape


class Stub:
    def __init__(self,b):self.b=b
    def iter_content(self,chunk_size):
        for j in range(0,len(self.b),499):yield self.b[j:j+499]


def test():
    sys.addaudithook(offline)
    t=np.round(A-28.25+CAD*np.arange(3400),8)
    s=b'BJD - 2454833, Corrected Flux\n'+b'\n'.join(
        ('%.8f, %.9f,'%(v,1.+.00015*np.sin(2.*v))).encode()for v in t)
    for tail in (b'',b'\n'):
        visible,meta=screen(Stub(s+tail),True)
        for bad in (False,True):
            raw='0'*64 if bad else meta['raw_sha256']
            import hashlib
            try:
                interior,m=partition_response(s+tail,t[0],t[0]+28.,t[0]+47.,
                        raw if bad else hashlib.sha256(visible).hexdigest(),meta['n_train'],meta['n_excluded'])
            except ValueError as exc:
                assert bad and 'reconstruction mismatch' in str(exc)
                continue
            assert not bad
            ti,yi=series(interior)
            expected=(t-.5*CAD>=A)&(t+.5*CAD<B)
            assert np.allclose(ti,t[expected],rtol=0.,atol=1.e-8) and m==len(ti)
    # Mirror the sign of both the modeled transit and the continuous background.
    y=np.random.default_rng(120002).normal(0.,500.,len(ti))-3500.*shape(ti-TREF,.078,.16)
    plus=training(ti,y);minus=training(ti,-y)
    fc=forecasts()
    assert np.isclose(fixed(plus,fc)['z'],-fixed(minus,fc)['z'])
    pos=measure(plus,fc);neg=measure(minus,fc)
    assert all(np.allclose(pos[k],neg[k][::-1])for k in pos)
    summary,common,weights,events,controls=adjudicate(plus)
    serialize(summary)
    assert np.allclose(weights.groupby(['mode','prior'])[['initial','dim','bright']].sum(),1.)
    assert len(controls)==910 and len(events)==55
    test=dict(synthetic=True,source_rows=len(t),expected_guarded_count=m,byte_reconstruction=True,
        malformed_digest_rejected=True,mirrored=True,normalization_verified=True,
        alias_event_rows=len(events),control_offsets=len(controls),mock_summary=summary)
    pin(LOCK/'self_test.json',serialize(test))
    print(test)


if __name__=='__main__':test()
