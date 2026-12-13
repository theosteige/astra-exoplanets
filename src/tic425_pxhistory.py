"""Resolve the evolving 2.216-day overlap template in early difference-image results.

Recompute the white-weight, empirical camera trial on all three available
prefixes of the *other signal*'s training fits. Preserve the initial survey
products. The final position and included pixel packet use all three.
"""
import tic425_pixels as pix
from tic425_pixels import *
from types import SimpleNamespace
D=HOME/'pixel_replay';D.mkdir(exist_ok=True)
def review():
    base=pix.models()
    files=sorted(HOME.glob('j2_main_*.parquet'))
    assert len(files)==3
    early=pd.read_csv(HOME/'locations_0.csv')
    early=early[(early['mode']=='motion')&(early['cov']=='white')&(early.cal=='emp')&(early.k==0)&(early['sample']=='visit')]
    tab=[];cmp=[]
    cat=pd.concat([stars().sort_values("r").head(6),stars()[stars().ID.astype(str).str.split('.').str[0]=='425561258']])
    for n in [1,2,3]:
        data=pd.concat([pd.read_parquet(f)for f in files[:n]],ignore_index=True)
        q=SimpleNamespace(label=base[2].label,**data.median(numeric_only=True).to_dict())
        pix.models=lambda:[base[0],base[1],q]
        frame.cache_clear()
        frames=[]
        for s in SECS+[13]:
            f=frame(s,False)
            for k,i,mid in events(s):
                if k:continue
                u=visit(T,s,k,i,pix.models(),'motion',True,f)
                if u is not None:frames.append(prep(u,'white'))
        zs=stat(frames)
        case=dict(ensembles=n,p2=q.period,e2=q.epoch)
        print(n,len(frames),q.period,q.epoch,flush=True)
        for name,ff in [('all',frames),('drop94',[g for g in frames if g.s!=94]),('tpf',[g for g in frames if g.s!=13])]:
            z=stat(ff);pos=fitpos(ff)
            for r in cat.itertuples():
                x,y=zip(*[sep(u,r)for u in ff])
                k=stat(ff,x,y,diff=True)
                cmp.append(dict(**case,tag=name,id=r.id,r=r.r,loss=z['ll']-k['ll'],**pos))
        for u in frames:
            a=stat([u]);r=early[early.cy==u.meta['cy']].iloc[0]
            tab.append(dict(**case,s=u.s,cycle=u.meta['cy'],z=a['z'],depth=a['dep'],initial_z=r.z,initial_depth=r.dep,error=a['dep']-r.dep))
    b=pd.DataFrame(tab);c=pd.DataFrame(cmp)
    b.to_csv(D/'overlap.csv',index=False)
    c.to_csv(D/'comparisons.csv',index=False)
    print(b.groupby('ensembles').error.apply(lambda x:abs(x).max()))
    print(c.query('ensembles==3 and tag=="all"')[['r','loss','east','north','se','sn']].round(3))
if __name__=='__main__':review()
