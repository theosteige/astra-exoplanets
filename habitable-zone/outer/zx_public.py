"""IRSA DR24 object identity and released-count projection only. No dates, magnitudes or quality values."""
from zx_fields import *
KEYS='oid ra dec field ccdid qid fid filtercode nobsrel ngoodobsrel'.split()
FOLDER=Z/'counts'
def make(rows):
    legal={x['column_name']for x in read(Z/'fields.csv.gz')}
    if not set(KEYS)<=legal:raise ValueError('metadata schema')
    cones=[]
    for r in rows:
        a,b,d=[float(r[k])for k in ['ra','dec','cone']]
        if not(0<=a<360 and -30.1<b<90 and 0<d<=9.):raise ValueError('unexpected direction')
        cones.append("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.9f,%.9f,%.10f))"%(a,b,d/3600.))
    return "SELECT "+','.join(KEYS)+" FROM "+CAT+" WHERE ("+' OR '.join(cones)+") AND fid IN (2,3)"
def start():
    safe();FOLDER.mkdir(exist_ok=True)
    a=read(Z/'pool.csv.gz');active=a[:12]
    y=look('counts/pilot',make(active),KEYS)
    print('N',len(y),Counter(x['filtercode']for x in y))
if __name__=='__main__':start()
