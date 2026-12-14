"""Independent exact-label and coordinate crosscheck for every existing RV forecast."""
from hx_audit import *
def verify():
    check();hosts=read(HXR/'priority.csv');allhits=[];rows=[]
    keys=NAMES+POSNS+'star_name talor_name cls_cps ra_j2000 dec_j2000 spirou_target_name eso_name'.split()
    for group in ['rv_neon','rv_coord','rv_infrared']:
        for f in sorted((Path('..')/group/'predictions').glob('frozen*.json')):
            pred=raw(f)['predictions'];p=[{k:t[k]for k in keys if k in t}for t in pred]
            loc=[];names=set()
            for v in p:
                r=coords(v)
                if r is None:r=sky(dict(ra=v.get('ra_j2000'),dec=v.get('dec_j2000')))
                if r is not None:loc.append(r)
                names.update(labels_only(v)|{idstring(str(z))for z in v.values()})
            nearest=[]
            for t in hosts:
                d=min((dist(pos(t,e),r)for e in YEARS for r in loc),default=np.inf)
                hits=aliases(t)&names
                if d<=400 or hits:allhits.append(dict(group=group,name=f.name,host=t['target_name'],sep=round(d,3),hits=' '.join(sorted(hits))))
                nearest.append(d)
            rows.append(dict(group=group,name=f.name,n=len(p),positioned=len(loc),names=len(names),sep=round(min(nearest),2),projected=sha(json.dumps(p,sort_keys=True).encode())))
    write(HXR/'forecasts.csv',rows);jwrite(HXR/'forecast_hits.json',dict(hits=allhits,keys=keys,epochs=YEARS))
    print('forecast summary',sum(r['n']for r in rows),sum(r['positioned']for r in rows),len(allhits));print(allhits[:6])
if __name__=='__main__':verify()
