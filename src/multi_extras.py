"""Sensitivity refits. The discovery and locked external predictions remain unchanged."""
from multi_fit import *
from multi_ext_lock import check
def flags():
    check()
    for j,t in enumerate([A,B,J,G]):
        # QLP can use noninteger storage for integral data quality flags.
        for mode in ['pdc','sap']:
            for s in star(t).secs+star(t).full:
                v=lc(t,s,mode)
                q=np.where(np.isfinite(v.qual),v.qual,1.).astype('i8')
                assert np.all(q[v.ok]==0)
                v.valid&=np.isfinite(v.qual)
                v.qual=q
        for n,s in [('flags',758630),('flags_sap',761400)]:
            fit(t,n,s+j)
if __name__=='__main__':flags()
