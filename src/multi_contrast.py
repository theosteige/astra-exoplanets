"""Reproduce the supplied contrast inputs.

For the SOAR plots, transform vector marker centers using labeled axes,
subtract 0.25 mag for bandpass/digitization and assume zero inner sensitivity.
Optical red speckle contrasts treated as approximate TESS curves.
"""
import numpy as np, pymupdf as pdf
from pathlib import Path
def save(t,k,a):
    q=Path('data/validation',str(t),k+'.csv')
    assert a[0,0]==0 and np.all(np.diff(a[:,0])>0) and np.all(a[:,1]>=0)
    np.savetxt(q,a,delimiter=',',fmt='%.7f')
def soar(t):
    f=next(Path(f'data/focused/{t}/fop').glob('*cz*.pdf'))
    with pdf.open(f)as d:
        q=d[0].get_drawings()
        dy=16 if t==63698669 else 25
        dx=8 if t==63698669 else 11
        j=1 if t==63698669 else 2
        x=np.array([q[dx+j*i]['rect'].x0 for i in range(7)])
        y=np.array([q[dy+j*i]['rect'].y0 for i in range(8)])
        assert np.std(np.diff(x))<.01 and np.std(np.diff(y))<.01
        points=[]
        for v in q[2:8]:
            r=v['rect'];assert len(v['items'])==8
            points.append([(.5*(r.x0+r.x1)-x[0])/(x[-1]-x[0])*3.,(.5*(r.y0+r.y1)-y[0])/(y[-1]-y[0])*7.])
        a=np.array(points)
        print(t,'markers',a.round(4).T)
        save(t,'soar',np.vstack(([[0.,0.],[.05,0.]],np.c_[a[:,0],np.maximum(0.,a[:,1]-.25)])))
def keck(t):
    f=next(Path(f'data/focused/{t}/fop').glob('*_plot.tbl'))
    a=np.loadtxt(f,delimiter=',',skiprows=9)
    save(t,'keck',a[:,:2])
def gem(t):
    for filt in ['832','562']:
        f=next(Path(f'data/focused/{t}/fop').glob('*913-'+filt+'*.dat'))
        a=np.loadtxt([l for l in f.read_text().splitlines() if not l.startswith('#')and len(l.split())==2])
        save(t,'g'+filt,np.array([[x,np.min(a[a[:,0]==x,1])]for x in np.unique(a[:,0])]))
if __name__=='__main__':
    for t in [80682484,28116365,63698669]:soar(t)
    for t in [28116365,356158613]:keck(t)
    gem(356158613)
