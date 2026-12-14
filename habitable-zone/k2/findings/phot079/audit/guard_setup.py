"""Derive a metadata-only control roster for independent raw-pixel feasibility."""
import sys
sys.path.insert(0,'.')
from repeat079_select import *
P=Path('tmp/phot079')
q=table(P/'census.csv');z=q[q.base=='True'];assert len(z)==68
cat=stellar();out=[]
for v in z.itertuples():
 b=cat.get(int(v.epic),{})
 out.append(dict(component=v.epic,center=v.epic,primary=True,epic=v.epic,tid=v.tid,Gaia=b.get('GAIA')or v.Gaia,
    tm_name=v.tm_name,ra=float(b.get('ra')or v.ra),dec=float(b.get('dec')or v.dec),pmra=b.get('pmRA')or 0.,pmdec=b.get('pmDEC')or 0.,
    train=v.train,test=v.test,Tmag=b.get('Tmag')or'',G=b.get('GAIAmag')or'',Kp=v.mag,ntic=v.ntic,known=v.known,
    extra=v.extra,prior_pool=v.pool,seen_calib=v.old,prior_fill=v.fill,H18=v.reserved,other_late=v.late))
emit(P/'member.csv',pd.DataFrame(out))
source=S/'guard.py';text=source.read_text().replace('tmp/repeat079','tmp/phot079')
text=text.replace("        ('interlock',", """        ('cascade',root/'ttv/cascade/pairs.csv',plain,False),
        ('repeat079',D/'repeat079/passages.csv',('epic','tid','Gaia','ra','dec'),True),
        ('interlock',""")
assert text.count("'cascade'")==1
(P/'guard.py').write_text(text)
pin(P/'late.csv',gzip.decompress((S/'late.csv.gz').read_bytes()))
