"""Projection checks on frozen dates, independent of any science value."""
from xm_dates import *
AUTH='48b8cb3f05fa0b617e5f9338024ca62254681738a6ea839edae52804fef07cf4'
def dates(tag):
    f=CAL/(tag+'.csv');r=json.loads((CAL/(tag+'.json')).read_text())
    if r['seal']!=AUTH or r.get('output')!=dig(f):raise ValueError('prior projection '+tag)
    a=read(f)
    if r['n']!=len(a):raise ValueError('length')
    return a
def projected():
    q=auth(AUTH)
    for r in q['public']+q['local']:
        p=CAL/(r['id']+'.json')
        if not p.exists():print('pending',r['id']);continue
        d=json.loads(p.read_text())
        if 'error'in d:print('failed',r['id'],d['error']);continue
        a=dates(r['id'])
        if len(a)!=r['expected']:raise ValueError('count')
        if r.get('params'):
            if list(a[0])!=r['params']['-out'].split(','):raise ValueError('columns')
            kinds=sorted({v.get(r['flag'],r['instrument'])for v in a})
            for k in kinds:
                t=np.asarray([num(x['BJD'])for x in a if x.get(r['flag'],r['instrument'])==k])
                print(r['id'],k,len(t),len(set(t.astype(int))),round(np.ptp(t),1))
        else:
            if list(a[0])!=r['columns']:raise ValueError('local')
            key=next(iter(r['where']))
            print(r['id'],Counter(z[key]for z in a))
if __name__=='__main__':projected()
