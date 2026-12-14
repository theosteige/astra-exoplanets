"""One-shot forecast commitment. Never reads a verification measurement."""
from metadata import *
O=Path('pre296')
files=['prediction.json','forecast.csv','scoring.py','test_fixtures.py','fixtures.json','transport.py','PROTOCOL.md']
assert not(O/'lock.json').exists() and not(O/'lock.sha256').exists() and not Path('test296').exists()
assert digest('split.json')=='f1a051ab4137396dce858c2f0ea180dc64c2cad5fd9044949929048a347ae32b'
s=load('split.json');d=load('acquired.json')
for p,h in {**s['sha256'],**d['source_sha256']}.items():assert digest(p)==h,p
assert digest('discovery.csv')==d['discovery_sha256']
static=['split.json','split.sha256','acquired.json','discovery.csv','flags.csv','flag_audit.csv','metadata/availability.json','acquire.py','flag_audit.py','periodogram.py','dynamical.py','challenge.py','minority.py','prediction_capacity.py','full296.py','quality.py','forward296.py','test_sources.py','make296.py','transit_power.py','chopping.py','chopping.json','full296.json','quality.json','minority.json','forward296.json','test_sources.json','seal296.py','challenge.json','stress.py','transit_capacity.json','ancillary.py','availability.py']
info=dict(utc=utc(),target='KIC 11497958 / Kepler-296 A',source='J/ApJS/225/9/table3',split_sha256=digest('split.json'),split_release='c7991ea0ac431fb13468420227c335e251a746d0',discovery='tn<1090',test={'tn':'1115..1522','1422.05':list(range(31,40))+[42],'1422.04':[17,18,19,20]},approval='Remote timestamp and explicit release before one unblinding. No individual tn>=1090 timing inspected at lock time.',sealed={p:digest(O/p)for p in files},inputs={p:digest(p)for p in sorted(set(static+list(s['sha256'])+list(d['source_sha256'])+[str(x)for x in Path('metadata').glob('flags_*.tsv*')]))})
save(O/'lock.json',info)
(O/'lock.sha256').write_text(digest(O/'lock.json')+'  lock.json\n')
print(info['utc'],digest(O/'lock.json'),len(info['sealed']),len(info['inputs']))
