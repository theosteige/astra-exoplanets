"""Rank all discoveries and empirical brightenings under the same summary rules."""
from freeze import *
from math import sqrt,log
import statistics
def get(row,k):
 return float(row[k])
def evaluate(st,z):
 t=lambda k:get(st,k)
 alt=z.get('aliases',[])
 flags=[]
 def flag(key,test):
  if test:flags.append(key)
 def response(kind):
  c=z.get(kind,{})
  return (c.get('z')or 0.)/z['scale']
 ap,psf,raw=[response(k)for k in ('ap','psf','raw')]
 nominal=z['seed']['rank'];ratio=z['ratio']
 scale=z['scale'];adjust=z['adjusted'];drop=z['adjdrop'];sector=z['adjsec']
 err=t('snTest24')*(z['rp']/2.4)**2*(t('refper')/z['period'])**(1/3)
 flag('period',not t('p_venus')<=z['period']<=t('p_mars'))
 flag('size',z['rp']>2.5)
 flag('events',z['n']<3 or z['nsec']<2)
 flag('consistency',z['npos']<.59*z['n']or z['maxw']>.67)
 flag('detection',adjust<5.78 or nominal<5.06 or drop<3.9 or sector<2.65)
 flag('duration',ratio<.50 or ratio>1.235)
 flag('eclipse',abs(z['parity']or 0.)>3.5 or z['secondary']>3.5 or z['short']>4.15)
 flag('reduction',min(ap,psf)<1.7 or raw<.57*adjust)
 flag('scatter',z['chi']/scale**2>max(2.4,1.+3.*sqrt(2./(z['n']-1))))
 flag('prediction',err<3.35 or t('hn')*19./z['period']<1.45)
 flag('inversion',z['opposite']>=max(7.,1.10*nominal))
 merit=.31*nominal+.23*adjust+.24*drop+.22*sector
 merit-=.33*max(0.,z['opposite']-nominal-.30)+.22*max(0.,abs(z['parity']or 0.)-2.)
 merit-=.45*max(0.,1.35-min(ap,psf))+.3*max(0.,z['chi']/scale**2-1.7)
 merit+=.35*min(1.,err/6.)+.2*(z['rp']<=1.6)
 return dict(rank=int(st['rank']),tic=st['tic'],method=z['seed']['method'],sign=z['sign'],index=z['index'],P=z['period'],E=z['epoch'],h=z['dur'],rp=z['rp'],ratio=ratio,S=z['flux'],N=z['n'],sectors=z['nsec'],seed=nominal,opposite=z['opposite'],adj=adjust,drop=drop,remove=sector,test=err,phases=scale,even=z['parity'],secondary=z['secondary'],short=z['short'],ap=ap,psf=psf,raw=raw,chi=z['chi']/scale**2,merit=merit,flags=','.join(flags)or '-')
def summarize(folder=D/'searches'):
 a=[];rows=[]
 for st in table(D/'roster.csv'):
  f=folder/(st['source_id']+'.json.gz')
  if not f.exists():continue
  d=json.loads(gzip.decompress(f.read_bytes()))
  assert d['source_id']==st['source_id'] and d['tic']==st['tic']and d['rank']==int(st['rank'])
  m=d['metrics'];a.append(dict(rank=d['rank'],tic=d['tic'],**m))
  rows.extend(evaluate(st,z)for z in d['fits'])
 return a,sorted(rows,key=lambda u:-u['merit'])
def tidy(rows,s,strict=True):
 a=[];seen=set()
 for r in rows:
  if r['sign']!=s or r['rank']in seen:continue
  if strict and r['flags']!='-':continue
  if {'period','size','events'}&set(r['flags'].split(',')):continue
  seen.add(r['rank']);a.append(r)
 return a
def table_out(p,rows):
 import io
 q=io.StringIO();w=csv.DictWriter(q,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 data=q.getvalue().encode()
 if p.suffix=='.gz':data=gzip.compress(data,mtime=0)
 if p.exists():assert p.read_bytes()==data
 else:p.write_bytes(data)
def show(base,save=False):
 stars,rows=summarize(base);print('Searched',len(stars),'entries',len(rows))
 if save:
  assert len(stars)==200
  table_out(D/'observed.csv',stars);table_out(D/'ranking.csv.gz',rows)
 for sgn in [1,-1]:
  ok=tidy(rows,sgn);allr=tidy(rows,sgn,False)
  print('Sign',sgn,'any',len(allr),'passing',len(ok),'rock',sum(r['rp']<=1.6 for r in ok))
  print('rank tic method index P rp N sectors seed opposite adj drop remove test ap psf raw chi merit flags')
  for r in ok[:8]+[x for x in allr if x['flags']!='-'][:3]:
   print(' '.join(str(round(r[k],3))if isinstance(r[k],float)else str(r[k])for k in 'rank tic method index P rp N sectors seed opposite adj drop remove test ap psf raw chi merit flags'.split()))
if __name__=='__main__':show(D/'searches','--freeze'in sys.argv)
