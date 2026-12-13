"""Freeze the out-of-transit reference parameters needed for aperture replay."""
import inspect
from tic425_aperture import *
from tic425_release import D,A
def run():
    forecast()
    print(inspect.getsource(mad))
    out={}
    with np.load(A/'pixels.npz')as px:
        for j in range(9):
            key=str(j)+'_'
            s=int(px[key+'sector'])
            if s==13:continue
            a,r,ok=frame(s,False)
            use=np.flatnonzero(np.isin(a.t,px[key+'t']))
            assert np.array_equal(a.t[use],px[key+'t'])
            q=weights(s,False)
            sel=px[key+'sel']
            z=np.zeros((2,len(sel)))
            for i,rule in enumerate(('core','outer')):
                d=q[rule,0]
                assert np.all(d.ok[use])
                assert set(np.flatnonzero(d.w)).issubset(set(sel))
                z[i]=d.w[sel]
                v=make(s,int(px[key+'cycle']),float(px[key+'tc']),False,rule,0,'motionsky',0)
                assert np.array_equal(v.t,a.t[use]),(s,rule,len(v.t),len(use))
            F=r.prf.T*r.cat.counts.to_numpy()
            for label,n in [('q',z),('dt',a.dt),('sky',a.sky[use]),('stars',F[sel,:2]),('pos',a.pos[use])]:
                out[key+label]=n
    np.savez_compressed(A/'aperture.npz',**out)
    print(len(out),'camera arrays exported')
if __name__=='__main__':run()
