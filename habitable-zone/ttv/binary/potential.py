"""Metadata-only review of Kepler host rejections, excluding every earlier active or reserved science host."""
from identity import *
from collections import Counter
def rows(n):return read(D.parent/n)
def d(q,z):return math.hypot((float(q['ra'])-float(z['ra']))*math.cos(math.radians(float(z['dec']))),float(q['dec'])-float(z['dec']))*3600.
def run():
 pre=rows('interior/all_host_metadata.csv.gz');active=[v for n in ['interior/metadata.csv','companion/identity.csv','wide/identity.csv']for v in rows(n)]
 used={t['KIC']for t in active}|set(json.loads((D.parent/'wide/history.json').read_text())['blocked'])
 menu={q['KIC']:q for q in rows('wide/menu.csv')}
 imaging={q['KIC']:q for q in rows('interior/static/furlan2.tsv')}
 screened=[]
 for r in pre:
  k=r['KIC'];m=menu.get(k,{});img=imaging.get(k,{})
  if k in used or r['excluded']!='False'or float(r['blocked'])<=180. or float(r['nearest'])<126. or min(d(r,v)for v in active)<180.:continue
  if float(r['sn16'])<7. or float(r['RUWE']or 10)>1.50 or float(r['prv'])>200. or float(r['kepmag'])<10.25:continue
  if not m.get('flags','unseen')or m.get('flags')=='no_confirmed_anchor':continue
  if not r['kepler_name']and not any(x['KIC']==k and int(x['confirmed'])>=1 for x in menu.values()):continue
  screened.append(dict(r,reason=m.get('flags','unseen'),Ncomp_imaged=img.get('Nc'),telescopes=img.get('Tel','')))
 screened.sort(key=lambda v:-float(v['sn16']))
 print(len(screened),Counter(t['reason']for t in screened));print([(v['KIC'],v['kepler_name'],v['reason'])for v in screened])
 write(D/'initial.csv',screened)
 pairs=[dict(KIC=t['KIC'],science=1,ra=t['ra'],dec=t['dec'],kepmag=t['kepmag'],quarters=t['st_quarters'],tm=t['tm_designation'])for t in screened]
 write(D/'pairs.csv',pairs)
 args={'-source':'J/A+A/696/A243/tablea1','-out.all':'1','-out.max':300,'KIC':','.join(v['KIC']for v in screened)}
 b=fetch('static/flagged.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',args,cap=450_000)
 if b:
  flags=read(D/'static/flagged.tsv')
  assert len(flags)==len(screened)
  write(D/'cross.csv',flags)
if __name__=='__main__':run()
