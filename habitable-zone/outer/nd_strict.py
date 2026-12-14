"""Quantify discovery route sensitivity lost to the strict period and alias vetoes."""
from nd_example import *
def audit():
    tests=[];blocks=[];sets=sample_sign(1);check=[]
    for s in STARS:
        g=grid(s,problem(sets,s));p=np.geomspace(num(STAR[s]['pin']),num(STAR[s]['pout']),320)
        for weight in [3.,8.]:
            cover=[]
            for k in p:
                c=aliases(s,g,dict(P=k,M=weight))
                tags=' '.join(sorted(set(a['tag']for a in c if a['block'])))
                blocks.append(dict(star=s,mass=weight,P=k,tags=tags))
                cover.append(not tags)
            check.append(dict(star=s,mass=weight,geometry=len(p),n_available=sum(cover),fraction=np.mean(cover)))
        raw=peaks(g)[0];v=aliases(s,g,raw)
        for kind in ['prior check','unmasked']:
            truth=TRUTH[s]if kind=='prior check'else p[next(v for v in range(127,len(p))if cover[v])]
            q=aliases(s,g,dict(P=truth,M=7.))
            tests.append(dict(star=s,kind=kind,P=truth,veto=int(any(k['block']for k in q)),tags=' '.join(sorted(set(k['tag']for k in q if k['block'])))))
    return check,tests,blocks
if __name__=='__main__':
    a,b,c=audit()
    for k,t in [('coverage.csv',a),('veto_tests.csv',b),('band.csv.gz',c)]:save(k,t)
    print(a,b)
