"""Training layout probes after timestamp. Prints only FITS identity and column names."""
from ranges import *
RELEASE='dd84442d9cee3083d65019d98a27c6d5bad8b547'
def probe(k):
 r,v=tables();src=next(d for d in v if int(d['KIC'])==k and d['role']=='train')
 ap=r[k]['survey']=='apex'
 at=0;log=[];summary=[];p=D/'layout'/f'{k}.json';p.parent.mkdir(exist_ok=True);assert not p.exists()
 try:
  for j in range(4):
   if at==int(src['expected']):break
   h,raw,body,end=header(src,at,log)
   keys=['XTENSION','EXTNAME','OBJECT','KEPLERID','GAIAID','QUARTER','TIMESYS','BJDREFI','CHANNEL','NAXIS1','NAXIS2']
   fields={t:h[t]for t in keys if t in h}
   fields['columns']=[h['TTYPE'+str(i+1)]for i in range(h.get('TFIELDS',0))]
   fields['recognized_q']=explicit(h,src,ap);fields.update(header=at,data=body,end=end);summary.append(fields)
   print(k,fields,flush=True)
   if fields['recognized_q']==int(src['quarter']):break
   at=end
 finally:
  atomic(p,(json.dumps(dict(allocation=H,release=RELEASE,src=src,summary=summary,requests=log),indent=1)+'\n').encode())
if __name__=='__main__':
 with ThreadPoolExecutor(2)as pool:list(pool.map(probe,[9269042,8958534]))
