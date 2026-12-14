"""A posteriori coordinate diagnostic. Apply a single unfit PMRA conversion to both A and B."""
from qa_geometry import *
def checkpos(x,c):
    dx=(x['ra']-num(c['ra16']))*3600.
    cos=np.cos(np.radians(num(c['dec16'])))
    ea=dx*cos-(x['epoch']-2016.)*num(c['pmra'])/1000.
    no=(x['dec']-num(c['dec16']))*3600.-(x['epoch']-2016.)*num(c['pmdec'])/1000.
    expected=(x['epoch']-2000.)*num(c['pmra'])/1000.*(cos-1.)
    return np.hypot(ea-expected,no),expected
def geom(x):
    stars={r['target_name']:r for r in read(QA/'stars.csv')}
    out=[]
    for v in x:
        name=v['star'];alt='Gl725B'if name=='Gl725A'else 'Gl725A'
        a,c=checkpos(v,stars[name]);b,d=checkpos(v,stars[alt])
        out.append(dict(**v,bias=c,East_adj=v['east']-c,same_adj=a,other_adj=b,consistent=int(a<1. and b>7.)))
    return out
def apply():
    a=geom(positions(metadata()[0]))
    for name in ['Gl725A','Gl725B']:
        sub=[v for v in a if v['star']==name]
        print(name,len(sub),sum(q['consistent']for q in sub))
        for key in ['same','other','east','north','East_adj','same_adj','other_adj']:
            print(key,np.round(np.quantile([q[key]for q in sub],[0,.1,.5,.9,1]),3))
    return a
if __name__=='__main__':apply()
