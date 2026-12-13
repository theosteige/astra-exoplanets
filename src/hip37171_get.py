from hip37171_fit import *
from multi_controls import get_cal
from multi_peers import one
import focus_scene as ps,gaia
from traceback import print_exc
bysector={7:[0,1],34:[41],61:[81],88:[121],108:[153],109:[155]}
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
def archives():
    import additional_surveys as ad, multi_external as me
    me.NAMES.update({T:'HD 61447',72748794:'HD 14412'})
    for t in (T,72748794):
        if not me.OUTFIELD(t).exists():me.safe(lambda:ps.report(t))
        h=ps.header(t)
        ad.C={str(t):(h['RA_OBJ'],h['DEC_OBJ'])};ad.check()
        for f in [me.spectra,me.wasp,me.dace,me.sky]:
            me.safe(lambda:f(t))
if __name__=='__main__':
    for arg in sys.argv[1:]:dict(get=get,peers=peers,archives=archives)[arg]()
