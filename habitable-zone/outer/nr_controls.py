"""Positive controls and inverted templates on discovery data only."""
from nr_model import *
@lru_cache(None)
def periods_of(star):
    if star=='TOI-756':return ['TOI-756 b','TOI-756 c']
    if star=='TOI-210':return ['TOI-210 b']
    if star=='GJ9066':return ['GJ 9066 c']
    return []
def controls(s,mode='primary'):
    out=[]
    for name in periods_of(s.star):
        z=prior(name)
        try:a=build(s,mode,skip=name)
        except ValueError:continue
        h=template(s.t,z);v,e,w=signed(a,h);v0,e0,w0=signed(a,-h)
        if not np.allclose([v,e,w],[-v0,e0,-w0]):raise ValueError('sign reversal')
        p=peak(a,z['P'])
        out.append(dict(star=s.star,planet=name,pipe=s.pipe,mode=mode,npoints=len(s.t),nights=len(set(s.night)),dof=a.dof,
                    assumed_K=z['K'],projected=v,sigma=e,Z=w,reverse_Z=w0,jitN=a.reml.get('NIRPS',''),jitH=a.reml.get('HARPS',''),**p))
    return out
def run():
    rows,idx=load();v,_,_=extract_all(rows,idx);out=[]
    for name in LIST:
        if not periods_of(name):continue
        for pipe in PIPES:
            s,drop=make(v,name,pipe)
            if s is None or len(s.t)<15:continue
            for mode in ('primary','simple','berv','trends','activity','red','stochastic','seasons'):
                q=controls(s,mode);out+=q
                if pipe=='main'and mode=='primary':
                    for r in q:print(r['planet'],r['nights'],np.round([r[k]for k in ('assumed_K','projected','sigma','Z','reverse_Z','K')],3))
    if out:write(N/'controls.csv.gz',out)
if __name__=='__main__':run()
