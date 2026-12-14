"""Only retrieve directory entries from the public ESA Gaia DR4 bulk metadata mirror."""
from gaia_static import *
import sys,xml.etree.ElementTree as ET
def inventory(s):
 assert '..'not in s and s.startswith('Gaia/gdr4/') and (s.endswith('/')or s=='Gaia/gdr4/Variability/VariEclipsingBinary/data/region=32')
 name='index_'+s.replace('/','_');p=D/(name+'.json')
 if p.is_file():return json.loads(p.read_text())
 source=P.parent/'remnant'/'gaia'/p.name
 if source.is_file():
  op=json.loads(source.read_text());assert op['prefix']==s and 'error'not in op
  p.write_text(source.read_text());return op
 url='https://gaia-dr4.eu-1.cdn77-storage.com/'
 record=dict(start=utc(),url=url,prefix=s)
 try:
  resp=requests.get(url,params={'prefix':s,'delimiter':'/'},timeout=(8,22));resp.raise_for_status()
  raw=resp.content
  assert len(raw)<1500000
  z=ET.fromstring(raw);assert z.findtext('{*}Prefix')==s
  record.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),truncated=z.findtext('{*}IsTruncated'),dirs=[q.findtext('{*}Prefix')for q in z.findall('{*}CommonPrefixes')],items={q.findtext('{*}Key'):[int(q.findtext('{*}Size')),q.findtext('{*}ETag')]for q in z.findall('{*}Contents')})
 except Exception as e:record['error']=repr(e)
 record.update(end=utc());p.write_text(json.dumps(record,indent=1)+'\n');return record
if __name__=='__main__':
 for suffix in sys.argv[1:]:
  result=inventory('Gaia/gdr4/'+suffix)
  print(suffix,result.get('dirs'),list(result.get('items',[]))[:4],result.get('error'))
