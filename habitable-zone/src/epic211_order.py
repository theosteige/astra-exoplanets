"""Verify target CCD equivalence without assuming Parquet row order.

The official full ESA file is in file order. The previously retrieved
subset was sorted by transit identifier. Compare all bytes after sorting
on (transit_id, AF), require both original hashes and preserve original
tile order for the detector. No counting, fit, selection or score changes.
"""
from epic211_windows import *
from epic211_recovery import verify
def canonical():
    verify()
    _,p=load()
    ref=json.loads((CCD/'provenance.json').read_bytes())['sources'][0]
    assert str(ref['source_id'])==GID
    q=CCD/ref['output_parquet']
    assert sha(q)==ref['output_sha256']
    a,b=[read_img(None,f,[int(GID)])for f in (p,q)]
    assert len(a)==len(b)==429
    assert np.unique(a[['tid','k']]).size==429
    assert np.sort(a,order=['tid','k']).tobytes()==np.sort(b,order=['tid','k']).tobytes()
    for x,y in ((a,'601d3d1ac3aee555245bf8dca8a84e5fe20bf4f007f153b2689705e136f34cb1'),
                (b,'3f69584c62239011fe968b95f9629343d8e86701c6f3a48eaa6cb03b02c124b3')):
        assert hashlib.sha256(x.tobytes()).hexdigest()==y
    f=ACQ/'target.npy'
    if not f.exists():np.save(f,a,allow_pickle=False)
    assert read_img('target').tobytes()==a.tobytes()
    print('Confirmed byte-identical samples in all 429 CCD windows, 50 visits, after sorting')
if __name__=='__main__':canonical()
