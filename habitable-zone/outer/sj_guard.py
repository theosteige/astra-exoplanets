"""Motion-aware, nonmeasurement overlap review of seven infrared targets."""
from xg_guard import *
from sp_meta import SP
from sp_positions import pos
SJ=Path('spjoint')
NAMES_RV=['GJ1151','Gl849','Gl317','Gl447','V* YZ Cet','Gl436','Gl617B']
LABELS={
 'GJ1151':['GJ 1151','J11509+483','LHS 316'],
 'Gl849':['GJ 849','J22096-046','BD-05 5715','HIP 109388'],
 'Gl317':['GJ 317','J08409-234','L 675-81'],
 'Gl447':['GJ 447','J11477+008','Ross 128','FI Vir'],
 'V* YZ Cet':['YZ Cet','J01125-169','GJ 54.1'],
 'Gl436':['GJ 436','J11421+267','HIP 57087'],
 'Gl617B':['GJ 617 B','J16167+672N','HD 147379 B']}
def select():
    a=[]
    for name in NAMES_RV:
        z=next(r for r in read(SP/'guard.csv')if r['target_name']==name)
        if z['prior_IR']!='0'or z['block']or z['passes']!='1':raise ValueError('conflict '+name)
        z.update(aliases='|'.join(LABELS[name]));a.append(z)
    return a
def intersect():
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if (SJ/'time_lock.json').exists():raise ValueError('sealed')
    a=select();write(SJ/'stars.csv',a)
    alias=[labels_only(t)|{idstring(k)for k in LABELS[t['target_name']]}|{'TIC'+k for k in t['tic'].split()}|{'GAIADR3'+t['source_id']}for t in a]
    xyz=np.vstack([[pos(t,yr)for t in a]for yr in EPOCHS]);assert np.isfinite(xyz).all()
    seen=[];hits=[]
    def one(name,rows):
        label=set();points=[];n=0;h=hashlib.sha256()
        for x in rows:
            n+=1;tags=labels_only(x);p=coords(x);q=track(x,p)if p is not None else []
            h.update(json.dumps([sorted(tags),[z.tolist()for z in q]]).encode())
            label|=tags;points.extend(q)
        gap=cKDTree(points).query(xyz)[0].reshape(-1,len(a)).min(axis=0)*206264.80625 if points else np.full(len(a),np.inf)
        count=0
        for j,t in enumerate(a):
            shared=alias[j]&label
            if shared or gap[j]<=400:
                hits.append(dict(name=t['target_name'],source=name,purpose=scope(name),sep=round(gap[j],5)if np.isfinite(gap[j])else'',shared=' '.join(sorted(shared))));count+=1
        seen.append(dict(source=name,n=n,locations=len(points),matches=count,purpose=scope(name),sha256=h.hexdigest()))
    for k,rows in programmes():
        if k not in OMIT:one(k,rows)
    for k,rows in additional():one(k,rows)
    one('K2-fill',read('../k2/tmp/fill/ten.csv'))
    one('XG',read('outerrv/roles.csv'))
    one('GJ687',[dict(tic=233193964,ra=264.1041731,dec=68.3336741,pmra=-320.67,pmdec=-1269.9)])
    one('IH',read('innerhosts/roles.csv'))
    if not {'K2-imaged','K2-drift','K2-singlefold','south','neid','K2-blocked','K2-latek','FFI-ridge','prior-file-prep','new-../ttv/ffi_footprint.csv','K2-fill','XG','GJ687'}<={x['source']for x in seen}:raise ValueError('fields')
    write(SJ/'overlap.csv',hits);write(SJ/'sources.csv',seen)
    print('stars',len(a),'registries',len(seen),'overlaps',len(hits))
    for t in NAMES_RV:print(t,' '.join(q['source']for q in hits if q['name']==t and q['purpose']=='RV-separate'))
if __name__=='__main__':intersect()
