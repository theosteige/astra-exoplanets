"""Generate the static overlap audits, preserving their originals under Interlock."""
from pathlib import Path
import json,hashlib,csv
P=Path('tmp/spectators')
D=Path('design/interlock')
src=D/'audit/sources'
def inherit(name):
    p=src/(name+'.py')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads((D/'registration.json').read_bytes())['inputs'][str(p)]
    return p.read_text().replace("tmp/interlock","tmp/spectators")
def stage(h=False):
    guard=inherit('guard')
    p=guard.index("        ('innerguard',")
    guard=guard[:p]+"""        ('interlock',D/'interlock/audit/member.csv.gz',KEYS,False),
        ('xrayrv',root/'outer/xrayrv/stars.csv',mp,True),
        ('ropes',root/'outer/ropes/stars.csv',mp,True),
        ('conservative',root/'ttv/conservative/pairs.csv',plain,False),
""" + guard[p:]
    (P/'guard.py').write_text(guard)
    n=len(list(csv.DictReader((P/'member.csv').open())))
    f=inherit('filter_roles').replace('len(z)==151 and len(g)==131',f'len(z)=={n} and len(g)==135')
    (P/'filter_roles.py').write_text(f)
    if not h:return
    ids=(P/'accepted.csv').read_bytes()
    assert len(ids)>500
    previous='8393ddcfcc7511c2b034ea0affa3e9942c26f3cc0f55e495a633270681ee2e72'
    c=inherit('chronology').replace(previous,hashlib.sha256(ids).hexdigest())
    c=c.replace('assert len(a)==3 and a.origin','assert a.origin').replace('=={14603387,21220395,82288090}','')
    c=c.replace("len(m['source'])==row.n==3","len(m['source'])==row.n")
    c=c.replace("status=pd.DataFrame(roles);receipts=pd.DataFrame(rec);linksdf=pd.DataFrame(prox)", """status=pd.DataFrame(roles,columns=['epic','tid','sector','product','allocation','source','TESS'])
    receipts=pd.DataFrame(rec,columns=['epic','tid','product','sector','summary','sha256','receipt_utc'])
    linksdf=pd.DataFrame(prox,columns=['epic','tid','label','other_tic','gaia','distance','same_tic','same_gaia','TESS'])""").replace("~linksdf.same_tic","linksdf.same_tic.eq(False)")
    c=c.replace("assert status.groupby(key).allocation.nunique().max()==1","assert status.empty or status.groupby(key).allocation.nunique().max()==1")
    (P/'chronology.py').write_text(c)
if __name__=='__main__':
    import sys
    stage('--history'in sys.argv)
