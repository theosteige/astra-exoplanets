"""Verify the NGTS discovery list, control inventory, and closed TESS role list. No network."""
import csv,gzip,hashlib,json,math,re,sys,collections
from pathlib import Path
from datetime import datetime,timezone
D=Path(__file__).resolve().parent
def sha(data):return hashlib.sha256(data).hexdigest()
def digest(p):return sha(p.read_bytes())
def load(p):return json.loads(p.read_text())
def stamp():return datetime.now(timezone.utc).isoformat()
def table(p):
 with (gzip.open(p,'rt') if p.suffix=='.gz'else p.open()) as f:return list(csv.DictReader(f))
SEAL='PLAN.md roster.csv published.csv withheld.csv.gz disposition.csv potential.csv exposures.csv tic_mast.csv guards.json source_receipts.json phids.json phstars.csv.gz crossprior.json reviews.json lineage.json aliases.py proposed.py masttic.py alltic.py phngts.py phresources.py phids.py screen.py power.py assemble.py freeze.py'.split()
CONTROL={'TOI-700','TOI-4559','TOI-712','TOI-4662','NGTS-4','TOI-470','NGTS-1'}
def verify(base=D):
 b=Path(base);a=load(b/'allocation.json');h=digest(b/'allocation.json')
 assert __debug__ and (b/'allocation.sha256').read_text()==h+'  allocation.json\n'
 assert set(a['sealed'])==set(SEAL)
 for n,d in a['sealed'].items():assert digest(b/n)==d,n
 roster=table(b/'roster.csv');controls=table(b/'published.csv');test=table(b/'withheld.csv.gz')
 assert len(controls)==12 and len(roster)==187 and len(test)==764
 assert set(p['hostname']for p in controls)==CONTROL
 science=[t for t in roster if t['role']=='science'];cal=[t for t in roster if t['role']=='control']
 assert len(science)==180 and len(cal)==7 and {v['host']for v in cal}==CONTROL
 assert set(v['SOURCE_ID']for v in controls)==set(v['key']for v in cal)
 assert [int(v['index'])for v in roster]==list(range(1,188))
 assert len(set(v['field']for v in roster))==58
 exposures={x['SOURCE_ID']:x for x in table(b/'exposures.csv')}
 assert len(exposures)==189 and len(table(b/'potential.csv'))==509
 assert len(table(b/'disposition.csv'))==len(table(b/'tic_mast.csv'))==182
 assert {v['key']for v in table(b/'disposition.csv')if v['active']=='True'}==set(t['key']for t in science)
 assert sum(int(t['NPTS_TOTAL'])for t in roster)==33322771
 assert sum(int(t['NPTS_TOTAL'])for t in science)==31860922
 for n in ('key','source_id','tic'):assert len({t[n]for t in roster})==len(roster)
 for r in roster:
  k=r['key'];m=exposures[k]
  assert re.fullmatch(r'NGTSJ[0-9]{6}\.[0-9][+-][0-9]{6}',k)
  assert r['tic'].isdigit() and r['source_id'].isdigit()
  assert all(m[f]==r[f]for f in ('field','start_day','end_day','camera','NPTS','NPTS_TOTAL'))
  assert 1<=int(r['NPTS'])<=int(r['NPTS_TOTAL'])<=250000
  assert '2015-09-01'<r['start_day']<r['end_day']<'2018-05-01'
 assert sum(float(t['rad'])<.25 for t in science)==133
 assert sum(int(t['ph_subjects'])>0 for t in science)==7
 assert all(float(t['guard'])>315 and float(t['more_guard'])>315 and 0<float(t['p_venus'])<float(t['p_mars']) and (float(t['rad'])<.25 or float(t['priority'])<=100)for t in science)
 assert all(r['role']=='test' and r['release']=='none' and 1<=int(r['sec'])<=110 for r in test)
 assert len({(r['source_id'],r['sec'])for r in test})==len(test)
 assert sum(int(t['sec'])>=97 for t in test)==244
 assert collections.Counter(x['source_id']for x in test)=={r['source_id']:int(float(r['total']))for r in science}
 return h
def seal():
 assert not(D/'allocation.json').exists()
 ext=D.parent/'horizons'
 names='catalogues.py census.py overlap.py match_catalog.py interfaces.py archives.py fieldmeta.py positive.py matches.csv stars.csv.gz visits.csv.gz controls.csv sources.json meta/release154.pdf meta/npts.gz'.split()
 lineage=dict(horizons={p:digest(ext/p)for p in names},ffi={p:digest(D.parent.parent/'ffi'/p)for p in ['cohort.py','mamajek.txt','frontier_proposal.json']})
 (D/'lineage.json').write_text(json.dumps(lineage,indent=1)+'\n')
 cap=dict(utc=stamp(),purpose='NGTS DR2, ground discovery only',archive='https://archive.eso.org/tap_cat/sync',table='safcat.NGTS_LC_V2',authorized='180 NGTS science directions plus 7 positive-control systems, after independent verification and release',closed='764 potential TESS science-sector pairs and all other observations',sealed={n:digest(D/n)for n in SEAL})
 (D/'allocation.json').write_text(json.dumps(cap,indent=1)+'\n')
 (D/'allocation.sha256').write_text(digest(D/'allocation.json')+'  allocation.json\n')
if __name__=='__main__':
 if sys.argv[1:]==['--seal']:seal()
 print('OK',len(SEAL),verify())
