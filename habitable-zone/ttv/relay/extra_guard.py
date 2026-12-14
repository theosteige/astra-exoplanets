"""Supplemental static check for post-registration RV-only assignments."""
from design import *
def run():
 p=D.parent.parent/'outer/novelrv/stars.csv'
 sha=digest(p);assert sha=='491513430075294fea53a061f2db8b750701f92fda56561165f014fb5d3ead18'
 r=rows(p);assert len(r)==8
 selected=rows(D/'field_guard.csv')+rows(D/'roster.csv')
 def pos(t,y):
  a=math.radians(float(t['ra16']));b=math.radians(float(t['dec16']))
  return a+math.radians(float(t['pmra']or 0.)*(y-2016.)/3.6e6)/math.cos(b),b+math.radians(float(t['pmdec']or 0.)*(y-2016.)/3.6e6)
 def sep(u,v):
  a,b=u;c,d=v
  return math.degrees(2*math.asin(math.sqrt(math.sin(.5*(b-d))**2+math.cos(b)*math.cos(d)*math.sin(.5*(a-c))**2)))*3600
 ep=[2000.,2009.,2011.,2013.5,2016.,2027.]
 def xyz(v):return [pos(v,y)for y in ep]
 s=set(t['TIC']for t in rows(D/'roster.csv'));g=set(v['GaiaDR3']for v in selected)
 assert not (s & ({v['tic']for v in r}|{'471012250'}))and not g&{v['source_id']for v in r}
 a=[pt for t in selected for pt in xyz(t)]
 out={v['source_id']:min(sep(x,y)for y in xyz(v)for x in a)for v in r};assert min(out.values())>400.
 print(len(selected),len(r),min(out.values()))
 (D/'extra_guard.json').write_text(json.dumps(dict(epochs=ep,hash=sha,minimum_by_source=out),indent=1)+'\n')
if __name__=='__main__':run()
