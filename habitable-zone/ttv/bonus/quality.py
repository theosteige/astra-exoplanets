"""Interpret the secondary quality mask using already released quarter Q5."""
from discovery import *
def inspect_quality():
 k=8958534;root=D/'derived';rec=load(root/f'{k}.json')
 assert rec['release']==RELEASE and rec['allocation']==H
 old=rec['sources'][0];assert old['q']==5
 r,t=allocation();row=t[k][0];assert int(row['quarter'])==5
 log=[];off,ix=inspect([row],True,log);raw,start,end=off[5]
 data=getbytes(row,start,end-1,log,'Quarter',5)
 assert sha(data)==old['sha256'] and sha(raw)==old['header_sha256']
 a=read_hdu(raw,data);desc=[]
 for key in ['QUALITY','SAP_QUALITY']:
  b,i=np.unique(a[key],return_counts=True)
  print(key,sorted(zip(i.tolist(),b.tolist()),reverse=True)[:12])
 for x in [a['QUALITY']==0,a['QUALITY']!=0]:
  for y in [a['SAP_QUALITY']==0,a['SAP_QUALITY']!=0]:
   z=x&y;v=a['FLUX'][z];d=np.diff(a['FLUX'])[z[1:]&z[:-1]]
   if len(v):
    u=dict(QUALITYzero=bool(x[0]==(a['QUALITY'][0]==0)),SAPzero=bool(y[0]==(a['SAP_QUALITY'][0]==0)),n=len(v),finite=int(np.isfinite(v).sum()),median=float(np.nanmedian(v)),delta=float(np.nanmedian(abs(d)))if len(d) else None)
    desc.append(u);print(u)
 atomic(D/'layout'/'quality.json',(json.dumps(dict(requests=log,stats=desc),indent=1)+'\n').encode())
if __name__=='__main__':inspect_quality()
