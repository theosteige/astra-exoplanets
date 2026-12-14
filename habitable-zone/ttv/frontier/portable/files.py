"""Read only S3 key and byte-count metadata, never photometry."""
from neighbors import *
from availability import ET,DATES
def inspect(k):
 name=f'{k:09d}';base=f'kepler/public/lightcurves/{name[:4]}/{name}/'
 assert not any(list(Path('../'+v).glob(f'*{k}*'))for v in ['kepler_scan','kepler_fit','kepler_cache','kepler_reserved'])
 b=fetch(f'list_{k}.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':base})
 if not b:return []
 root=ET.fromstring(b)
 assert root.findtext('{*}IsTruncated')=='false'
 keys={v.findtext('{*}Key'):int(v.findtext('{*}Size')) for v in root.findall('{*}Contents')}
 out=[]
 for q in range(1,18):
  key=base+'kplr'+name+'-'+DATES[q]+'_llc.fits'
  if key in keys:out.append(dict(KIC=k,quarter=q,key=key,expected=keys[key],inventory=sha(b)))
 return out
def run():
 metadata.P=Z/'lists';metadata.P.mkdir(exist_ok=True)
 a=units()
 assert set(a.KIC[a.cal])==set(CONTROLS)and sum(a.core)==213
 m=[]
 for k in a.KIC:
  m+=inspect(k)
 pd.DataFrame(m).to_csv(Z/'keys.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 print('Files',len(m),'bytes',sum(v['expected'] for v in m),'hosts',len(set(v['KIC'] for v in m)),flush=True)
if __name__=='__main__':run()
