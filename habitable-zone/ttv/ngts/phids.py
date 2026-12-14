"""Extract only TIC identifiers from table 1 of the Planet Hunters NGTS paper."""
from phresources import base
from aliases import *
import requests,re,hashlib,collections
def run():
 u=base+'ajad32c8t1_mrt.txt';h=hashlib.sha256();names=collections.Counter();head=[];flag=False;length=0
 with requests.get(u,stream=True,timeout=(12,55))as r:
  r.raise_for_status()
  for line in r.iter_lines(chunk_size=65536):
   length+=len(line)+1;h.update(line+b'\n')
   if len(head)<35:head.append(line.decode(errors='ignore'))
   if not flag:
    if re.match(rb'^\s*[0-9]{5,11}\s+[0-9]{7,11}\s+',line):flag=True
    else:continue
   tokens=line.split()
   if not tokens or not tokens[0].isdigit():continue
   names[int(tokens[0])]+=1
 print('table',length,len(names),sum(names.values()),head[:3],flush=True)
 (D/'phids.json').write_text(json.dumps(dict(url=u,normalized_sha256=h.hexdigest(),bytes_with_lf=length,example_header=head[:21],unique=len(names),rows=sum(names.values())),indent=1)+'\n')
 (D/'phstars.csv.gz').write_bytes(gzip.compress(('tic,n_subjects\n'+''.join(f'{key},{n}\n'for key,n in sorted(names.items()))).encode(),mtime=0))
if __name__=='__main__':run()
