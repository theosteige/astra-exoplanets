"""Static orbit and identity reconciliation for binary-flagged stars."""
from identity import *
def num(x,default=0.):return float(x)if x not in ['',None,'nan']else default
def run():
 props={v['KIC']:v for v in read(D/'initial.csv')}
 koi=[v for v in read(K/'koi.csv.gz')if v['kepid']in props]
 ps=read(K/'ps.csv.gz');wds=read(D/'wds.csv')
 cat=D.parent/'eclipse/current.csv'
 assert digest(cat.read_bytes())==json.loads(Path(str(cat)+'.meta.json').read_text())['sha256']
 # Only the published catalog period and mean eclipse depths are used.
 eb={a[0]:dict(period=a[1],primary=a[3],secondary=a[4]) for a in csv.reader(cat.read_text().splitlines())if a and a[0]in props}
 save(D/'eb_matches.json',dict(sha256=digest(cat.read_bytes()),source=json.loads(Path(str(cat)+'.meta.json').read_text()).get('url'),records=eb))
 docs=[];catalog=[];aliases={}
 for v in read(D/'identity.csv'):
  k=v['KIC'];h=props[k];ko=[z for z in koi if z['kepid']==k];an=[z for z in ko if z['koi_disposition']=='CONFIRMED']
  p=[v0 for v0 in ps if v0['tic_id']=='TIC '+v['TIC']or v0['gaia_dr3_id']=='Gaia DR3 '+v['GaiaDR3']]
  prior=sorted(set(num(y['pl_orbper'])for y in p if all(abs(num(y['pl_orbper'])/num(z['koi_period'])-1.)>.002 for z in an)))
  catalog.extend(p)
  anchors=sorted(num(z['koi_period'])for z in an)
  matrix=[a for a in wds if a['KIC']==k]
  att=eb.get(k,{});period=att.get('period','')
  alias=next((z['kepoi_name']for z in an if period and abs(num(period)/num(z['koi_period'])-1.)<.0001),'')
  aliases[k]=dict(KIC=k,TIC=v['TIC'],GaiaDR3=v['GaiaDR3'],tm=v['tic_tm'],KOI=[z['kepoi_name']for z in ko],planet=[z['pl_name']for z in p])
  docs.append(dict(KIC=k,name=h['kepler_name'],confirmed=len(an),anchors=' '.join(map(str,anchors)),prior=' '.join(map(str,prior)),sep=min((num(z['sep2'])for z in matrix),default=0.)or '',nKOI=len(ko),nNEA=len(p),EB=period,EB_anchor=alias,EB_mean_depth=att.get('primary',''),flags=h['reason']))
 write(D/'menu.csv',docs);write(D/'all_kois.csv',koi);write(D/'all_ps.csv',catalog);save(D/'preliminary_aliases.json',aliases)
 print(len(koi),'KOIs',len(catalog),'PS rows',len(eb),'EB entries',[(d['KIC'],d['EB'],d['EB_anchor'])for d in docs if d['EB']])
if __name__=='__main__':run()
