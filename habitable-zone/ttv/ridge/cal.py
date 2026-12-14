"""Public NASA observing schedule, dates only, no stellar information."""
from freeze import *
from datetime import datetime as DT
import html
def dates():
 p=D/'metadata/TESS_calendar.html';assert digest(p)==read(p.with_name(p.name+'.meta.json'))['sha256']
 calendar={};z=html.unescape(p.read_text())
 ref=DT(2014,12,8,12)
 for body in z.split('</tr>'):
  m=re.search(r'>(?:[sS]|Sector\s*)0*(\d+)</a>',body)
  if not m:continue
  n=int(m[1]);s=re.findall(r'\b20\d\d\s+[A-Za-z]+\s+\d+\b',body)
  if len(s)!=2:continue
  a,b=[(DT.strptime(' '.join(v.split()),'%Y %b %d')-ref).total_seconds()/86400. for v in s]
  if n in (46,99,1751):continue
  if not 7<b-a<65:continue
  calendar[n]=(a,b)
 return calendar
if __name__=='__main__':
 cal=dates();print('range',len(cal),min(cal),max(cal),sorted(set(range(39,111))-set(cal)))
 for sec in (39,61,98,109):print(sec,cal.get(sec))
