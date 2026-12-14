"""Before allocation, rerun latest K2 and TESS direction guards and verify every retained date."""
from hx_power import *
def confirm():
    ids0=read(HXR/'priority.csv');rows=[]
    for f,n,expect in [(Path('../k2/design/faint19/sample.csv'),441,'3c6a6508f0a52bdcf8baec7c669dede46adec6a6f431244a710c53af35f9d9ca'),(Path('../astra-exoplanets/habitable-zone/revisit/allocation.csv.gz'),2457,None)]:
        if expect and dig(f)!=expect:raise ValueError('K2 digest')
        keys=[t for t in ['tid','tic','Gaia','source_id','ra16','dec16','pmra','pmdec']if t in columns(f)]
        src=fieldlist(f,keys)
        if len(src)!=n:raise ValueError('roster')
        tags=set().union(*[labels_only(t)for t in src])
        pp=np.array([pos(t,y)for t in src for y in YEARS]);tree=cKDTree(pp)
        for h in ids0:
            d,j=tree.query(np.array([pos(h,e)for e in YEARS]));sep=float(min(d)*206265.)
            if tags&aliases(h)or sep<=400.:raise ValueError('guard')
            rows.append(dict(source=f.parent.name,sha256=dig(f),n=n,id=h['id'],name=h['target_name'],nearest=round(sep,4),labels=0))
    write(HXR/'audit/late_guards.csv',rows)
    print([(q,min(x['nearest']for x in rows if x['source']==q))for q in ('faint19','revisit')])
def roster():
    inp=read(HXR/'audit/plans.csv');plans={ID1:'spread',ID2:'pfs'}
    a=[r for r in inp if r['design']==plans[r['id']]]
    if Counter((x['id'],x['arm'],x['source'])for x in a)!={(ID1,'D','rvbank'):62,(ID1,'D','new25'):23,(ID1,'T','new25'):36,(ID2,'D','rvbank'):6,(ID2,'D','daceB'):44,(ID2,'D','new25'):99,(ID2,'T','pfs'):41}:raise ValueError('counts')
    clk=load_clock();dates=[]
    for key in SELECTION:
        sel=[x for x in a if x['id']==key];D=[x for x in sel if x['arm']=='D'];T=[x for x in sel if x['arm']=='T']
        prior=[x for x in clk if x['id']==key and x['role']in ('B2','G2')]
        for role,v,r in [('D-vs-reserved',D,prior),('T-vs-reserved',T,prior),('T-vs-D',T,D)]:
            d0=np.asarray([num(x['jd'])for x in v]);d1=np.asarray([num(x['jd'])for x in r])
            delta=np.abs(d0[:,None]-d1[None,:])
            if min(delta.ravel())<=.60 or set(np.floor(d0))&set(np.floor(d1))or set(np.rint(d0))&set(np.rint(d1)):raise ValueError('overlap '+key+role)
            dates.append(dict(id=key,compare=role,left=len(v),right=len(r),minimum=round(float(np.min(delta)),8),shared_floor=0,shared_rounded=0))
    return a,dates
if __name__=='__main__':
    if(HXR/'allocation.json').exists():raise FileExistsError
    confirm();a,d=roster();write(HXR/'roster.csv',a);write(HXR/'distance.csv',d)
    print(len(a),d)
