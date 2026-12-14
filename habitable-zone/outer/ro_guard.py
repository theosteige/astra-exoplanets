"""HD 176986 and GJ 328 static positions only, with all earlier masks."""
from gp_guard import *
import gp_guard
RO=Path('ropes')
ALIAS={'HD 176986':'HD176986|HIP93540|HIP 93540|HD 176986', 'GJ 328':'GJ328|Gl 328|Gl328|HIP 43790|HIP43790|Gliese 328'}
def select():
    RO.mkdir(exist_ok=True)
    jr_guard.J=RO;jr_guard.CHOICES=ALIAS
    jr_guard.stars()
def guard():
    gp_guard.G=RO
    fields='tic source_id ra16 dec16 pmra pmdec'.split()
    orig=xm_guard.extras
    def extra():
        yield from orig()
        for tag,f in [('GP','gaps/stars.csv'),('GG','harpn649/stars.csv')]:yield tag,xm_guard.fieldlist(Path(f),fields)
        yield 'Kp-innerguard',xm_guard.fieldlist(Path('../ttv/innerguard/pairs.csv'),'KIC ra dec'.split())
        yield 'K2-interlock',xm_guard.fieldlist(Path('../k2/tmp/interlock/member.csv'),'epic tid Gaia ra dec pmra pmdec'.split())
    xm_guard.extras=extra
    gp_guard.audit()
if __name__=='__main__':
    if sys.argv[1]=='stars':select()
    elif sys.argv[1]=='audit':guard()
    else:raise ValueError('stage')
