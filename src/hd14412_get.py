from hd14412_fit import *
from multi_controls import get_cal
from multi_peers import one
import focus_scene as ps,gaia
from traceback import print_exc
bysector={3:[0],30:[15],97:[53,54],105:[59],107:[60],108:[61]}
def times(s):
    h=origin(0)
    return [h.e+h.p*i for i in bysector[s]]
def get():
    ps.gettic(T)
    for v in (4,3):
        try:gaia.neighbors(T,v)
        except Exception:print_exc()
    ps.report(T)
    x=ps.catalog(T)
    x.to_csv(HOME/'field.csv',index=False)
    print(x[['source_id','r','mag','ruwe','radial_velocity']].sort_values('r').head(10).round(3).to_string(index=False),flush=True)
    for s in SECS:
        try:
            tm=times(s); print(s,len(tm),flush=True)
            ps.retrieve(T,s,tm,k='tp',span=.82)
            get_cal(T,s)
            ps.prfgeom(T,s,'tp')
        except Exception: print_exc()
def peers():
    for s in SECS:
        try:one(T,s,times(s))
        except Exception:print_exc()
if __name__=='__main__':
    for arg in sys.argv[1:]:dict(get=get,peers=peers)[arg]()
