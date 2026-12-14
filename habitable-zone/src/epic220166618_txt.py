"""Read two-column K2SFF text with its extra trailing delimiter.

The original decision is retained. This is a separate post-control diagnostic
and cannot change the joint pass/fail rule, even if it recovers a signal.
"""
from epic220166618_c8 import *
def read(text):
    assert text.splitlines()[0].strip()==b'BJD - 2454833, Corrected Flux'
    # C8 data lines (but not the heading) end in a comma.
    lines=text.splitlines()
    assert all(line.strip().endswith(b',') and line.count(b',')==2 for line in lines[1:]if line.strip())
    clean=b'\n'.join(line.strip().rstrip(b',')for line in lines)+b'\n'
    return decode(clean,'SFF')
def run():
    d=verify()
    assert (HOME/'result.json').exists()
    rows={}
    for e in [*CTRL,EP]:
        b,m=fetch(e,'SFF')
        if b is None:continue
        if e in CTRL:
            name,P,mid,h,amp=CTRL[e]
            clocks=[(name,[mid-2457000.,P,h,.16,amp],None)]
        else:
            clocks=[(f['tag'],[f[k]for k in ('btjd','period','hours','ingress')]+[f['sign']*f['depth_ppm']],f)for f in manifest()]
        x=read(b)
        for nm,par,f in clocks:
            rec=decision(x,par,f)
            rows[nm]=rec
            print(nm,rec['status'],round(rec.get('adjusted',0.),2),flush=True)
    dump(HOME/'sff_format_diagnostic.json',dict(original=sha(HOME/'result.json'),
           modification='Removed terminal comma from two-column SFF rows. Original status is unchanged.',series=rows))
if __name__=='__main__':run()
