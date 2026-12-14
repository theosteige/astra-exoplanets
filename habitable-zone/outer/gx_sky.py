"""Copy only TESS geometry and catalogue noise model for the quality-eligible sample."""
from gx_active import *
def extract():
    safe()
    labels={x['source_id']for x in read(U/'matched.csv.gz')}
    fields='source_id tmag guard gcns_sep ipd_frac_multi_peak tic2 group n nT nL n111 north total'.split()
    old=Path('../ttv/horizons');geometry=[]
    for name,keys in [('stars',fields),('visits','source_id sec cam ccd row col'.split())]:
        f=old/(name+'.csv.gz');out=U/('geo_'+name+'.csv.gz')
        with gzip.open(f,'rt')as fin:data=[{k:t[k]for k in keys}for t in csv.DictReader(fin)if t['source_id']in labels]
        write(out,data);geometry.append(dict(name=name,full=dig(f),subset=dig(out),n=len(data),fields=keys));print(name,len(data))
    f=Path('../ffi/frontier_proposal.json');noise=json.loads(f.read_bytes())['beta']
    jwrite(U/'geometry.json',dict(input=dig(U/'matched.csv.gz'),files=geometry,noise=dig(f),beta=noise))
if __name__=='__main__':extract()
