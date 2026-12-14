"""Proposed optical-primary roles and optional IR sensitivity check, never a blind test."""
from qa_point import *
def roles():
    a=geom(positions(metadata()[0]));_,_,_,_,_,guards=calendar()
    T=np.array([num(r['bjd'])for r in read(QA/'so.csv')if r['prior']=='reserve'])
    if len(T)!=60:raise ValueError('test mask')
    x=[]
    for v in a:
        overlap=any(v['night']in g for g in guards.values())
        matched=v['same_adj']<1. and v['other_adj']>7. and v['same']<v['other']and abs(v['north'])<1.
        use=not overlap and matched and v['star']=='Gl725A' and min(abs(v['BJD']-T))>1.01
        x.append(dict(**v,overlap=int(overlap),use=int(use)))
    if any(row['use']and row['star']!='Gl725A'for row in x):raise ValueError('companion')
    return x
def diagnostic():
    x=roles()
    so,dr=optical();t=sets(so,dr,x);p=power(t)
    for f,rows in [('aux_geometry.csv.gz',x),('aux_power.csv',p)]:
        a=QA/f
        if not a.is_file():write(a,rows)
        elif read(a)!=[{k:str(y)for k,y in z.items()}for z in rows]:raise ValueError('changed')
    for a in ['Gl725A','Gl725B']:
        r=[v for v in x if v['star']==a]
        print(a,len(r),sum(v['consistent']for v in r),max(v['same_adj']for v in r),min(v['other_adj']for v in r),sum(v['use']for v in r))
    print({k:len(v)for k,v in t.items()})
    for row in p:
        if row['noise']=='standard'and row['mass']in (3.,5.,10.):
            print(row['rotation'],row['mass'],np.round([row[k]for k in ['D','R','pass64','pass65']],3))
if __name__=='__main__':diagnostic()
