"""Reuse identity-only audit functions with output rooted solely in yields/."""
from yr_targets import *
import xm_guard,xm_history
new=Path('../k2/tmp/triplet/guard.csv')
Q=Path('../k2/tmp/serendip/guards64.csv')
def latest():
    if dig(new)!='9a9c1d8b19e43abbdfa1b161a6906a2d34b60cef8dcc2ebc6f49253a9ff4fd92' or dig(Q)!='3ea8f5cdc841b6f2033928270fde8b31b73c9a2ce00170cc905388bd7520b19a':raise ValueError('K2')
    for name,p,cols in [('k2-triplet',new,'tid Gaia ra16 dec16 pmra pmdec'),('k2-serendip',Q,'tid Gaia ra16 dec16 pmra pmdec'),
                        ('prime-companion',Path('../ttv/companion/potential.csv'),'KIC ra dec'),('xm',XM/'priority.csv','tic source_id ra16 dec16 pmra pmdec')]:
        yield name,xm_guard.fieldlist(p,cols.split())
def run():
    if (YR/'time_lock.json').exists():raise ValueError('frozen')
    extras=xm_guard.extras
    def expanded():
        yield from extras()
        yield from latest()
    xm_guard.XM=YR;xm_guard.extras=expanded
    xm_guard.verify()
    xm_history.XM=YR;xm_history.CHOSEN=list(SOURCES)
    xm_history.main()
if __name__=='__main__':run()
