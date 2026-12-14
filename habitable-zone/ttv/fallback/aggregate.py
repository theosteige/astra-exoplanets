"""Read Gaia public catalog metadata using strict per-column HTTP byte ranges. No epoch columns."""
from gaia_index import *
import struct,pyarrow as pa,pyarrow.parquet as pq
aliases=json.loads((P/'aliases.json').read_text())
ids={v['GaiaDR3']:k for k,v in aliases.items()}
assert len(ids)==60
primary=ids.copy()
import csv
neighbors=[v for v in csv.DictReader((P/"field.csv").open())if v["host"]in aliases and v["science"]=="0"]
ids.update({v["GaiaDR3"]:v["host"]for v in neighbors})
assert len(ids)==1332 and all(ids[x]==k for x,k in primary.items())
def meta(item,n,etag,tag,fields=None):
 out=D/(tag+'.json')
 if out.is_file():
  doc=json.loads(out.read_bytes());assert doc['requested_fields']==fields and item==doc['source']and doc['targets_sha']==hashlib.sha256(json.dumps(ids,sort_keys=True).encode()).hexdigest();return doc
 assert fields and set(fields)<=set('source_id known_system gaia_candidate_id gaia_confirmed_id origin solution_type transit_period frequency orbital_period period period_error eccentricity eccentricity_error inclination inclination_error mass_ratio mass_ratio_error'.split())
 assert 0<n<24000000 and any(item.startswith(t)for t in ['Gaia/gdr4/Performance_verification/GaiaExoplanetCandidates/data/','Gaia/gdr4/Variability/VariEclipsingBinary/data/','Gaia/gdr4/Variability/VariPlanetaryTransit/data/','Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/data/'])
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
  if fields==['source_id','frequency']and 'frequency'not in names:
   fields=['source_id',next(v for v in ['orbital_period','period']if v in names)]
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
  report['targets_sha']=hashlib.sha256(json.dumps(ids,sort_keys=True).encode()).hexdigest()
  report['requested_fields']=fields
  report['exact']=[x for x in res.to_pylist()if str(x['source_id'])in ids]

  print('Matches',report['exact'],flush=True)
 (D/(tag+'.json')).write_text(json.dumps(report,indent=1)+'\n')
 return report
