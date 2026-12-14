"""Classify hidden filename roles by machine, preserving the redaction."""
from tt_ground_metadata import *
def run():
    check_forecast()
    if (G/'second.json').exists():raise FileExistsError('sealed')
    t='259377017';src=json.loads((G/'sources.json').read_bytes())[t]
    a=requests.get(src['url'],timeout=(10,55));a.raise_for_status();assert hashlib.sha256(a.content).hexdigest()==src['raw_sha256']
    names={str(z['fid']):z['fname']for z in a.json()['files']}
    out=[]
    for r in read(G/'files.csv'):
        if r['potentially_unblinding']=='0':continue
        fid=r['fid'];f=names[fid];assert hashlib.sha256(f.encode()).hexdigest()==r['fname_sha256']
        if re.search('note|comment|report|readme|results|neigh|NEB|_near_',f,re.I):role='non-curve or comparison file'
        elif re.search('data|measure|_LC[.]|bjd|flux',f,re.I):role='curve'
        else:role='ambiguous'
        out.append(dict(fid=fid,role=role,source_sha256=src['raw_sha256']))
    print('hidden names',Counter(r['role']for r in out));write(G/'redactions.csv',out)
if __name__=='__main__':run()
