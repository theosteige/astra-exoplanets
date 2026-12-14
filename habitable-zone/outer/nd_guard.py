"""Identity-only guard across the current and earlier searches. No NEID data or RV columns."""
from nd_static import *
import yr_guard,xm_guard,xm_history
def main():
    if (ND/'time_lock.json').exists()or(ND/'guard.csv').exists():raise ValueError('already run')
    base=xm_guard.extras
    def additional():
        yield from base()
        yield from yr_guard.latest()
        for label,f,cols in [('K2-left','../k2/tmp/left/directions.csv','tid Gaia ra16 dec16 pmra pmdec'),('K2-knear','../k2/tmp/knear/directions.csv','tid GAIA ra16 dec16 pmra pmdec'),('Kepler-wide','../ttv/wide/identity.csv','TIC GaiaDR3 ra16 dec16 pmra pmdec'),('YR-10','yields/stars.csv','tic source_id ra16 dec16 pmra pmdec')]:
            yield label,xm_guard.fieldlist(Path(f),cols.split())
    xm_guard.XM=ND;xm_guard.extras=additional
    xm_guard.EPOCHS=xm_history.EPOCHS=[1991.25,*xm_guard.EPOCHS]
    xm_guard.verify()
    xm_history.XM=ND;xm_history.CHOSEN=list(LOOK)
    existing=xm_history.refs
    def safe_refs():
        for tag,p in existing():
            if tag.startswith('rv_neid-'):continue
            yield tag,p
    xm_history.refs=safe_refs;xm_history.main()
if __name__=='__main__':main()
