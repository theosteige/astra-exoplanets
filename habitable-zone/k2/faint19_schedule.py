"""Static K2 calendar diagnostics. No timestamps read or inferred from a held-out series."""
from pathlib import Path
import io,csv,math,json,hashlib,gzip,sys

ROOT=Path('design/faint19')
def store(name,b):
    p=ROOT/name
    if p.is_file():assert p.read_bytes()==b
    else:p.write_bytes(b)

def table(p):
    raw=p.read_bytes()
    return list(csv.DictReader(io.StringIO((gzip.decompress(raw)if p.suffix=='.gz' else raw).decode())))

def out(rows):
    f=io.StringIO()
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return f.getvalue().encode()

def digest(b):
    return hashlib.sha256(b).hexdigest()

def roster():
    rows=[r for r in table(ROOT/'candidates.csv.gz')if r['reserved_ok']=='True']
    assert len(rows)==441
    for c in ('epic','tid','Gaia','tm_name'):
        assert len({r[c]for r in rows if r[c]})==len(rows)
    fields=list(table(Path('design/extended19/sample.csv'))[0])+[
       'faint','joint','K2_only','internal_r','k2_internal','k2_per_transit','interior_p']
    targets=[]
    for r in rows:
        assert r['test']==r['kind']=='blocked'
        assert not r['prior']and not r['alternate_product']and r['two_min']=='0'
        assert float(r['nearest'])>=315+float(r['pad'])and r['duplicate']=='False'
        r.update(role='censored_discovery',block='reserved',external_use='forbidden')
        targets.append({k:r[k]for k in fields})
    b=out(targets);store('sample.csv',b)
    print('Roster',len(rows),digest(b))
    return rows

def estimate(r,label,p):
    """Integrate over phase by exact breakpoints of the continuous intervals."""
    d=float(r['dur_h'])/24.*(p/float(r['prg']))**(1./3.)
    intervals=((d/2,27.75-d/2),(47.25+d/2,68.-d/2),(28.25+d/2,46.75-d/2))
    knots=sorted({0.,p,*[limit%p for interval in intervals for limit in interval]})
    # The first alias is the ideal undiluted K2 template in the roster. For
    # the adverse treatment, assume dilution from every catalog contaminant
    # in the TIC aperture and a 1.5x noise inflation. Actual apertures differ.
    z=float(r['k2_per_transit'])*math.sqrt(d*24./float(r['dur_h']))
    adverse=z/1.5/(1.+float(r['blend']))
    metrics={}
    for left,right in zip(knots[:-1],knots[1:]):
        mid=.5*(left+right)
        a,b,h=[math.ceil((stop-mid)/p)-math.ceil((start-mid)/p)for start,stop in intervals]
        w=(right-left)/p
        ok=min(a,b)>=1 and a+b>=3
        vals=dict(visible=ok,one=h>=1,two=h>=2,coincident=ok and h>=1,two_with_visible=ok and h>=2,
                  n_visible=a+b,n_test=h)
        for rad,tag in ((1.25,'125'),(1.60,'160'),(2.25,'225')):
            for noise,stem in ((z,'ideal'),(adverse,'adverse')):
                scale=noise*rad**2
                vals[stem+'_'+tag]=ok and h>=1 and scale*math.sqrt(a+b)>=9. and scale*math.sqrt(h)>=5.
        for k,v in vals.items():metrics[k]=metrics.get(k,0.)+w*v
    assert abs(metrics['n_test']-(18.5-d)/p)<1.e-9
    assert 0.<=metrics['two_with_visible']<=metrics['coincident']<=1.0000001
    return dict(epic=r['epic'],case=label,period=p,duration=d,z_per_earth=z,z_per_adverse=adverse,
                **{k:round(v,9)for k,v in metrics.items()})

def calc(rows):
    records=[];report=[]
    for label,epoch in [('inner_optimistic',lambda r:1.08*float(r['prv'])),
                        ('inner_conservative',lambda r:float(r['prg'])),
                        ('mid_conservative',lambda r:math.sqrt(float(r['prg'])*float(r['pmg'])))]:
        group=[estimate(r,label,epoch(r))for r in rows]
        records+=group
        mean={k:round(sum(v[k]for v in group)/len(group),7)for k in list(group[0])[6:]}
        report.append(dict(case=label,targets=len(group),**mean))
        print(label,*[(k,mean[k])for k in ('coincident','two_with_visible','ideal_160','adverse_160')])
    store('phase.csv.gz',gzip.compress(out(records),compresslevel=6,mtime=0))
    store('phase_mean.csv',out(report))


if __name__=='__main__':calc(roster())
