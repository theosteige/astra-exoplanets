"""TOI-178 alias diagnostic on unmasked discovery TESS epochs.
For each clock, infer local timing offsets from adjacent known-planet transits.
"""
import json,math
from ch_series import star,refs,tess_path,clean,read,C
from ch_inventory import write
from ch_fetch import digest
import triage
from kb_stress import local
import numpy as np
def obs(t,s):
    p=tess_path(t,s);meta=json.loads(p.with_suffix('.json').read_bytes())
    if meta['extracted_sha']!=digest(p):raise ValueError('digest')
    with np.load(p)as a:return clean(a['t'],a['f'],star(t),[])
def timed(z,e,d,delta,depth,step=1./24./20):
    centers=np.arange(e-delta,e+delta+.1*step,step)
    stats=[]
    for m in centers:
        a=triage.window(z,m,d)
        if not a or a[1]<.42 or a[2]<.08:continue
        dep=np.linspace(0.,2*depth,61)
        l=triage.delta(a[0],dep)
        j=np.argmax(l)
        stats.append((l[30],m,dep[j],math.sqrt(max(0.,2*l[j])),a[1]))
    if not stats:return
    i=max(stats);a,b,c,f,k=i
    return dict(best_epoch=b,hours=(b-e)*24.,z=f,depth=c,covered=k,at_expected_ll=a)
def run():
    t=251848941;out=[]
    for letter,m,s in [('d',3203.,69),('f',4289.441666666667,107)]:
        known=next(x for x in refs()[0][t]if x.name.endswith(' '+letter))
        n=round((m-known.e)/known.p);cen=known.e+n*known.p;offset=m-cen;d=known.width/24.
        for sec in ([69]if letter=='d'else[106,107]):
            z=obs(t,sec)
            for j in range(-4,5):
                e=cen+j*known.p
                if not z[0][0]-.1<e<z[0][-1]+.1:continue
                a=timed(z,e,d,9./24.,known.depth)
                if a:
                    r=dict(planet=known.name,sector=sec,relative_cycle=j,linear=e,bjd=2457000.+a['best_epoch'],candidate_offset_hours=offset*24.,**a)
                    print(known.name,sec,j,*(round(float(r[k]),4)for k in ('linear','best_epoch','hours','z','depth','at_expected_ll')))
                    out.append(r)
    write('ttv.csv',out)
if __name__=='__main__':run()
