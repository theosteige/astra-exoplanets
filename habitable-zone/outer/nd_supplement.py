"""Metadata-only late guard for the 14 December NEID pilot."""
from nd_static import *
def build():
    if (ND/'time_lock.json').exists()or(ND/'late.csv').exists():raise ValueError('already recorded')
    rows=[];epochs=np.array([1991.25,1995,1999,2000,2006,2009,2012,2014,2015.5,2016,2018,2020,2021,2022,2023,2024,2025,2026,2027])
    for f,label in [('ttv/binary/pairs.csv','prime'),('k2/design/left19/sample.csv','C19')]:
        p=Path('..')/f
        a=read(p);ra=np.array([num(x.get('ra16',x['ra']))for x in a]);dec=np.array([num(x.get('dec16',x['dec']))for x in a])
        pmx=np.array([num(x.get('pmra'),0)for x in a]);pmy=np.array([num(x.get('pmdec'),0)for x in a])
        tr=ra+(epochs[:,None]-2016)*pmx/3.6e6/np.cos(np.radians(dec));td=dec+(epochs[:,None]-2016)*pmy/3.6e6
        for s in read(ND/'stars.csv'):
            if any(s['tic']==x.get('tid')or s['source_id']in [x.get('Gaia'),x.get('source_id')]for x in a):raise ValueError('ID')
            d=np.array([angle(s,tr,td,ep)for ep in epochs]);i,j,k=np.unravel_index(np.argmin(d),d.shape)
            if not d[i,j,k]>400:raise ValueError('sky')
            rows.append(dict(star=s['hostname'],source=f,sha256=dig(p),control=label,n=len(a),minsep=d[i,j,k],nearest=a[k].get('epic',a[k].get('KIC')),epoch=epochs[i],epoch2=epochs[j]))
        print(label,len(a),min(x['minsep']for x in rows if x['control']==label))
    write(ND/'late.csv',rows)
    original=BASE/'catalog/neidl2_schema_columns.csv'
    if not(ND/'schema.csv').exists():(ND/'schema.csv').write_bytes(original.read_bytes())
    if dig(original)!=dig(ND/'schema.csv'):raise ValueError('schema')
if __name__=='__main__':build()
