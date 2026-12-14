"""Repeat the unsuccessful static DR4 catalog query, leaving its first error intact."""
from gi_eb import *
if __name__=='__main__':
    f=G/'binary.json';d=json.loads(f.read_bytes());p=G/'dr4.json';assert not p.exists()
    ids=d['gaiadr4.nss_two_body_orbit']['ids']
    out=archive('SELECT source_id,ruwe,ipd_frac_multi_peak FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(sorted(ids.values()))+')')
    out['ids']=ids;p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    for r in out['rows']:
        if num(r['ruwe'])>1.3 or num(r['ipd_frac_multi_peak'])>1.:print(next(t for t,k in ids.items()if k==r['source_id']),r)
