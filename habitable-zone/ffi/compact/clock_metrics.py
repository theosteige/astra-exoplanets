from pathlib import Path
import ctypes as c, numpy as np, json
from collections import defaultdict
import refine as r, search as s, holdout as h, extract as x
fn=c.CDLL(str(Path('phase_grid.so').resolve())).phgrid
fn.argtypes=[c.c_void_p,c.c_void_p,c.c_int,c.c_void_p,c.c_void_p,c.c_int,c.c_void_p]+4*[c.c_double]+[c.c_void_p]
fn.restype=None
def phases(rows):
    t=np.ascontiguousarray(np.concatenate([row[1] for row in rows]),dtype='d')
    y=np.ascontiguousarray(np.concatenate([row[2] for row in rows]),dtype='d')
    ends=np.ascontiguousarray(np.cumsum([len(row[1]) for row in rows]),dtype='i4')
    pars=np.ascontiguousarray([[row[3],row[4]]for row in rows],dtype='d')
    def grid(ep,p,dur,sign,frac):
        epochs=np.ascontiguousarray(ep+frac*p,dtype='d')
        out=np.zeros((len(epochs),3))
        fn(t.ctypes.data,y.ctypes.data,len(rows),ends.ctypes.data,pars.ctypes.data,len(epochs),epochs.ctypes.data,p,dur,.1,sign,out.ctypes.data)
        return out.T
    return grid
def integrated(rows,clock):
    d=clock['duration_hours'];p=clock['period_days'];sign=clock['sign']
    edge=4*d/(24*p);frac=np.r_[0.,np.linspace(edge,1-edge,1024)]
    calc=phases(rows);score=np.zeros(len(frac));mass=np.zeros(len(frac))
    epoch_contrib=defaultdict(float);sector_contrib=defaultdict(float)
    assert sum(v['count']for v in clock['draws'])==64
    for sample in clock['draws']:
        ep=sample['t0_btjd'];per=sample['period_days'];w=sample['count']/64.
        a,b,n=calc(ep,per,d,sign,frac)
        ok=(b>0)&(n>=2)
        add=np.zeros(len(ok));add[ok]=w*a[ok]/np.sqrt(b[ok])
        score+=add;mass[ok]+=w
        if not ok[0]:continue
        obs=r.windows(rows,ep,per,d,sign)
        ev=r.visits(obs,[0.,0.,d,.1])
        assert abs(w*r.pack(ev)['z']-add[0])<1.e-6
        for row in ev.itertuples():
            delta=w*row.delta_chi_linear/np.sqrt(b[0])
            epoch_contrib[int(row.n)]+=delta;sector_contrib[int(row.sec)]+=delta
    assert abs(score[0]-sum(epoch_contrib.values()))<1.e-5
    cov=mass[1:]>=.75;q=score[1:][cov]
    phase=np.column_stack([frac,score,mass]);phlen=int(len(q))
    out=dict(covered_mass=mass[0],nphase=phlen,epoch=epoch_contrib,sector=sector_contrib,score=score[0],passed=False)
    if phlen<512 or mass[0]<.75:
        out.update(reason='insufficient clock-weighted coverage');return out,phase
    scale=max(1.,s.mad(q));z=score[0]/scale
    pval=(1+int((q>=score[0]).sum()))/(1+len(q))
    npos=int(sum(t>0 for t in epoch_contrib.values()));npossec=int(sum(t>0 for t in sector_contrib.values()))
    de=z-max(epoch_contrib.values())/scale;ds=z-max(sector_contrib.values())/scale
    inv=-q.min()/scale
    passed=z>=5 and pval<.002 and inv<z and npos>=2 and npossec>=2 and min(de,ds)>=2.5
    out.update(adj=z,scale=scale,p=pval,npos=npos,npossec=npossec,drop=de,dsec=ds,inverse_max=inv,passed=bool(passed))
    return out,phase
def read_nonempty(g,secs):
    rows=[];empty=[]
    for sec in secs:
        path=h.H/f'{g}_s{sec:03d}.npz'
        assert x.digest(path)==json.loads(path.with_suffix('.json').read_text())['extracted_sha256']
        with np.load(path)as src:
            valid=(src['quality']==0)&np.isfinite(src['t'])&np.isfinite(src['flux']).all(axis=(1,2))
            if not valid.any():empty.append(sec);continue
        rows.append(h.rawflux(g,sec))
    return rows,empty
