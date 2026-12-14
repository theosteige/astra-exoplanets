"""Search existing published stellar or catalog summary flags only. No event times retrieved."""
from identity import *
def run():
 files={};known=read(D/'kois.csv');selected=read(D/'roster.csv')
 out=[]
 for r in selected:
  out.append(dict(KIC=r['KIC'],class3=r['photclass'],KOI=[a['kepoi_name']for a in known if a['kepid']==r['KIC']]))
 for tag in ['kane2','holczer2']:
  p=D.parent/'metadata'/f'{tag}.tsv';d=read(p);files[tag]=dict(sha256=digest(p.read_bytes()),rows=len(d))
  for t in out:
   t[tag]=[{k:v for k,v in c.items()if k in ['KOI','OvRat','KOIprt','f_KOIprt','V','Dur','Depth','SNR','Nt','Per']}for c in d if c['KIC']==t['KIC']]
 for t in out:
  t['prior_variable']=bool(t['class3'])
  t['prior_ttv']=max([int(c['OvRat']or 0)for c in t['kane2']]+[0])>=6 or any(c['V']=='V'for c in t['holczer2'])
 print('variable',sum(t['prior_variable']for t in out),'TTV',[(t['KIC'],[c['OvRat']for c in t['kane2']])for t in out if t['prior_ttv']])
 save(D/'activity.json',dict(catalogs=files,stars=out))
if __name__=='__main__':run()
