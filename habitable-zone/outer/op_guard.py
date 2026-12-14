"""GJ 411 static identity and field checks for SOPHIE audit. No observation dates or velocities."""
from jr_guard import *
import jr_guard,dt_guard
A=Path('ohp');STAR='GJ 411'
def star():
    if (A/'stars.csv').exists() or (A/'time_lock.json').exists():raise ValueError('sealed')
    s,=[q for q in read('neid4/stars.csv')if q['hostname']==STAR]
    if s['source_id']!='762815470562110464'or s['tic']!='166646191':raise ValueError('direction')
    alt='GJ 411|Lalande21185|Gliese 411|Gliese411|Lal 21185|LaL 21185|LHS 37|BD+36 2147|HIP54035|HD95735|Gaia DR3 '+s['source_id']+'|TIC '+s['tic']+'|2MASS J'+s['tm']
    s.update(aliases=s['aliases']+'|'+alt)
    write(A/'stars.csv',[s])
def audit():
    jr_guard.J=A;dt_guard.U=A;prev=xm_guard.extras
    def extra():
        yield from prev()
        for tag,p,fields in [('JR8','novelrv/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('DT2','pairir/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('K2-twovisit','../k2/tmp/twovisit/member.csv','tid Gaia ra dec pmra pmdec')]:
            yield tag,xm_guard.fieldlist(Path(p),fields.split())
    xm_guard.extras=extra;jr_guard.audit()
    dt_guard.run()
if __name__=='__main__':
    if sys.argv[1]=='star':star()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('mode')
