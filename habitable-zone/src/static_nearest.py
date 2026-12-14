"""Only static identifications and aggregate DR4 classifications, no RV or epoch columns."""
import static_pairir as p
b=p.b
import os,json
from pathlib import Path
Dest=b.OUT/'performance.json'
def profiles():
   targets={**b.SOURCES}
   out={'stars':targets,'catalogues':{}}
   for k,fields in [('NearestStarsDynamics','source_id designation common_name model_type sys multiplicity simbad gliese dr3_source_id hip objtype sptype distance_pc mass radius teff'),
                    ('GaiaExoplanetCandidates','source_id gaia_candidate_id gaia_confirmed_id known_system origin solution_type comments')]:
       root='Performance_verification/'+k
       raw,index=b.fetch(root+'/_data_file_sizes.txt')
       f,s=raw.decode().strip().split()
       assert f=='./data/'+k+'.parquet'
       rr=b.Remote(root+'/'+f[2:],int(s))
       par=b.pq.ParquetFile(rr,pre_buffer=False)
       cols=fields.split()
       z=par.read(columns=cols,use_threads=False).to_pandas(types_mapper=b.pd.ArrowDtype)
       assert len(z)==par.metadata.num_rows and not z.empty
       def get(sid):
           a=z[z.source_id.eq(sid)]
           return json.loads(a.to_json(orient='records'))
       assert get(int(z.source_id.iloc[0]))
       out['catalogues'][k]=dict(total=len(z),columns=cols,index=index,segments=rr.receipts,matches={t:get(sid)for t,sid in targets.items()})
       print(k,len(z),out['catalogues'][k]['matches'])
   return out
if __name__=='__main__':
   assert __debug__
   result=profiles()
   data=(json.dumps(result,indent=2,allow_nan=False)+'\n').encode()
   if Dest.exists():assert Dest.read_bytes()==data
   else:Dest.write_bytes(data)
   print(b.dig(data),b.used)
