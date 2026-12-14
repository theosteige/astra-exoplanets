"""Explore only catalog rows and provenance. No light-curve requests are sent."""
from association import *
LAY=D/'layout'
npts=table(D/'exposures.csv');sizes={s['field']:int(s['NPTS_TOTAL'])for s in npts}
def static(q,key):
 dest=LAY/(key+'.gz');rec=LAY/(key+'.json')
 if not dest.exists():
  req=stamp()
  assert q.startswith('SELECT SOURCE_ID,CCDX,CCDY,RA_NGTS,DEC_NGTS FROM safcat.NGTS_SOURCE_CAT_V2 WHERE NPTS_TOTAL=') and q.split('=')[-1].isdigit()
  p=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=35000,QUERY=q)
  r=requests.get(URL,params=p,timeout=(10,90),headers={'User-Agent':'NGTS-DR2-source-association/1.0'})
  r.raise_for_status();b=r.content
  assert b.startswith(b'SOURCE_ID,') and len(b)<5.e6
  save(dest,gzip.compress(b,mtime=0));record(rec,dict(label=key,requested=req,received=stamp(),url=r.url,length=len(b),sha256=sha(b)))
 b=gzip.decompress(dest.read_bytes());assert load(rec)['sha256']==sha(b)
 return b
def field(name):
 LAY.mkdir(exist_ok=True)
 n=sizes[name]
 q=f'SELECT SOURCE_ID,CCDX,CCDY,RA_NGTS,DEC_NGTS FROM safcat.NGTS_SOURCE_CAT_V2 WHERE NPTS_TOTAL={n}'
 b=static(q,name)
 data=pd.read_csv(io.BytesIO(b),float_precision='round_trip')
 assert len(data)<35000 and data.SOURCE_ID.is_unique
 data['idx']=np.arange(len(data))
 data['yidx']=np.argsort(np.argsort(data.CCDY,kind='stable'),kind='stable')
 return data.set_index('SOURCE_ID')
def compare(entries):
 for f in sorted({v['field']for v in entries if v['matches'] and v['matches'][0]['key']!=v['key']}):
  a=field(f)
  print(f,len(a),np.round(np.percentile(np.diff(a.CCDY),[5,25,50,75,95]),2),flush=True)
  for v in entries:
   if v['field']!=f or not v['matches']:continue
   key=v['matches'][0]['key']
   t=a.loc[v['key']];w=a.loc[key]
   print(' ',v['index'],int(t.idx),int(w.idx-t.idx),int(t.yidx),int(w.yidx-t.yidx),round(w.CCDY-t.CCDY,2),flush=True)
if __name__=='__main__':
 import sys
 compare(load(ROOT/f'flagmatch_{sys.argv[1]}.json'))
