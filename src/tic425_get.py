"""Original 2-min pixel products, peer windows and external archive coverage."""
from tic425_fit import *
from multi_controls import get_cal
from multi_peers import one
import focus_scene as ps, gaia
import traceback
def times(s):
    v=lc(T,s);tm=[]
    for j in range(3):
        h=origin(j)
        for i in cycles(v,h.p,h.e,h.d):
            mid=h.e+i*h.p
            if np.sum((abs(v.t-mid)<.65*h.d)&v.ok)>3:tm.append(float(mid))
    return sorted(tm)
def get():
    ps.gettic(T)
    for v in (4,3):gaia.neighbors(T,v)
    ps.report(T)
    x=ps.catalog(T)
    x.to_csv(HOME/'field.csv',index=False)
    print(x[['source_id','r','mag','ruwe','radial_velocity']].sort_values('r').head(10).round(3).to_string(index=False),flush=True)
    for s in SECS:
        tm=times(s)
        print(s,len(tm),flush=True)
        ps.retrieve(T,s,tm,k='tp',span=.64)
        get_cal(T,s)
        ps.prfgeom(T,s,'tp')
def peers():
    for s in SECS:one(T,s,times(s))
def archives():
    import additional_surveys as ad, multi_external as me
    me.NAMES.update({T:'TOI-2215',262880065:'TOI-2256',24400247:'HIP 25490'})
    for t in (T,262880065,24400247):
        if not me.OUTFIELD(t).exists():me.safe(lambda:ps.report(t))
        h=ps.header(t)
        ad.C={str(t):(h['RA_OBJ'],h['DEC_OBJ'])};ad.check()
        for f in [me.spectra,me.wasp,me.dace,me.sky]:
            me.safe(lambda:f(t))
    a=pd.read_csv(R/'submitted_files.csv')
    q=a[a.tic==T]
    for row in q[q.fname.str.lower().str.endswith(('.txt','.dat','.pdf'))].itertuples():
        me.safe(lambda:me.exofopfile(row))
if __name__=='__main__':
    for arg in sys.argv[1:]:dict(get=get,peers=peers,archives=archives)[arg]()
