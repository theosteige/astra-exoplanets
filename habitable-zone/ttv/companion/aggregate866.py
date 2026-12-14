"""Read Gaia public catalog metadata using strict per-column HTTP byte ranges. No epoch columns."""
from gaia_index import *
import struct,pyarrow as pa,pyarrow.parquet as pq
ID='2102794517586604288'
def meta(item,n,etag,tag,fields=None):
 records=[];url='https://cdn.gea.esac.esa.int/'+item
 def grab(a,b,field):
  assert 0<=a<b<=n and b-a<5000000
  req=dict(Range=f'bytes={a}-{b-1}',**{'Accept-Encoding':'identity'})
  start=utc()
  with requests.get(url,headers=req,stream=True,timeout=(8,25))as response:
   assert response.status_code==206 and response.headers['Content-Range']==f'bytes {a}-{b-1}/{n}',(response.status_code,dict(response.headers))
   z=response.content; assert len(z)==b-a
   records.append(dict(start=start,end=utc(),field=field,range=req['Range'],status=206,etag=response.headers.get('ETag',''),sha256=hashlib.sha256(z).hexdigest()))
   return z
 tail=grab(n-8,n,'catalog footer size');size=struct.unpack('<I',tail[:4])[0]
 assert tail[-4:]==b'PAR1'and size<2000000
 raw=grab(n-8-size,n-8,'catalog schema and column locations')+tail
 pf=pq.ParquetFile(pa.BufferReader(b'PAR1'+raw))
 names=pf.schema.names
 report=dict(source=item,size=n,etag=etag,url=url,columns=names,requested=records,nrows=pf.metadata.num_rows,groups=pf.num_row_groups)
 print(n,pf.metadata.num_rows,pf.num_row_groups,names,flush=True)
 if fields:
  assert not any('epoch'in k or 'time'in k or 'date'in k.replace('candidate','') for k in fields)
  assert set(fields)<=set(names)
  block=bytearray(n);block[:4]=b'PAR1';block[-len(raw):]=raw
  for j in range(pf.num_row_groups):
   for f in fields:
    col=pf.metadata.row_group(j).column(names.index(f))
    beg=col.dictionary_page_offset if col.has_dictionary_page else col.data_page_offset
    end=beg+col.total_compressed_size;assert end<=n-len(raw)
    block[beg:end]=grab(beg,end,f)
  res=pq.ParquetFile(pa.BufferReader(block)).read(columns=fields,use_threads=False)
  print('Read',res.num_rows,'rows',res.column_names,flush=True)
  ids=set([ID])
  report['requested_fields']=fields
  report['exact']=[x for x in res.to_pylist()if str(x['source_id'])in ids]
  report['same_hp12']=[x for x in res.to_pylist()if int(x['source_id'])>>35==int(ID)>>35]
  print('Matches',report['exact'],report['same_hp12'],flush=True)
 (D/(tag+'.json')).write_text(json.dumps(report,indent=1)+'\n')
 return report
if __name__=='__main__':
 info=inventory('Gaia/gdr4/Performance_verification/GaiaExoplanetCandidates/data/')
 item,(n,etag)=next(iter(info['items'].items()))
 fields=sys.argv[1:]or None
 meta(item,n,etag,'identifiers'if fields else 'schema',fields)
