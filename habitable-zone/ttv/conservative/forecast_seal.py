"""One-time lock prepared prior to any new H or historical calibration file access."""
from test_lock import *
def seal():
 assert __debug__
 for n in ('unlock.json','tests','results','forecast/lock.json','forecast/lock.sha256'):assert not (D/n).exists()
 latest,p,c=audit(D);names=selected(D)
 assert len(names)==len(set(names))
 LOCK,REMOTE=locks(D)
 assert all(b'/'+b'Users/' not in (D/n).read_bytes()for n in names)
 stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
 assert stamp>latest
 a=dict(utc=stamp,allocation=LOCK,remote_discovery=REMOTE,scope='Only listed DR25 LC test files after independent remote confirmation plus twelve already spent control visits by whole-file receipt. No pixel studies or other observations.',bytes=sum(int(v['expected']) for v in p['science_files']),files=[v['key']for v in p['science_files']],control={k:v['H']for k,v in c['control'].items()},inputs={n:digest(D/n)for n in names})
 f=D/'forecast';save(f/'lock.json',a);h=digest(f/'lock.json')
 with (f/'lock.sha256').open('x')as g:print(h+'  lock.json',file=g)
 assert verify_test(D)[0]==h
 print('Verified',h,stamp,'inputs',len(names),'bytes',sum((D/n).stat().st_size for n in names))
if __name__=='__main__':
 assert sys.argv[1:]==['seal'];seal()
