"""DR3-to-DR4 association ledger and proper-motion fallbacks without epoch data."""
from align import *
from collections import defaultdict
def ids():
 t=list(rows(D/'stars.csv'));f=dr4_ids()
 row=next(v for v in t if v['KIC']=='10905746')
 ps=[o for o in rows(K/'ps.csv.gz')if o['pl_name']=='Kepler-1651 b'];assert len(ps)==1
 tic=ps[0]['tic_id'].split()[-1];g=ps[0]['gaia_dr3_id'].split()[-1]
 assert g==f[row['KIC']]['source_id']and tic=='48353358'
 row.update(TIC=tic,GaiaDR3=g)
 for v in t:
  assert v['GaiaDR3'].isdigit()and v['TIC'].isdigit()
  v['dr4_id']=f[v['KIC']]['source_id']
 return t
def get():
 t=ids();a=[r['dr4_id']for r in t];b=[r['GaiaDR3']for r in t]
 q=[s for s,o in zip(b,a)if s!=o]
 cols='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak'
 if q:tap('dr3_alt','SELECT '+cols+' FROM gaiadr3.gaia_source WHERE source_id IN ('+','.join(q)+')')
 for i in range(0,len(a),50):
  batch=a[i:i+50]
  tap('adj_'+str(i),'SELECT * FROM gaiadr4.dr3_neighbourhood WHERE source_id IN ('+','.join(batch)+')')
def fields():
 fields=json.loads((D/'cones.json').read_text());links={};missing=[]
 for k,y in fields.items():
  if k=='6278762':y.sort(key=lambda z:0 if z['source_id']=='2101486923385239808'else 1)
 d3={x['source_id']:x for s in ['0','40','80','alt']for x in rows(D/f'field/dr3_{s}.csv')};ad=defaultdict(list)
 for n in ['0','50']:
  for r in rows(D/f'field/adj_{n}.csv'):ad[r['source_id']].append(r)
 for x in ids():
  k=x['KIC'];z=fields[k][0];g=z['source_id'];key=x['GaiaDR3'];p=d3.get(key,{})
  link=[r for r in ad[g]if r['dr3_source_id']==key]
  good=len(link)==1 and link[0]['probable_match'].lower()in ['1','true','t']
  links[k]=dict(KIC=k,ID3=key,ID4=g,good=good,possible=ad[g],dr3=p,motion='DR4')
  if not good and not z['pmra']and g==key and p.get('pmra')and len(link)==1:
   # The archive does not mark a probable match for these high-motion sources.
   # Require same ID, precise independent PM propagation and magnitude consistency.
   dx=(float(z['ra'])-float(p['ra']))*3.6e6*math.cos(math.radians(float(z['dec'])))-1.5*float(p['pmra'])
   dy=(float(z['dec'])-float(p['dec']))*3.6e6-1.5*float(p['pmdec'])
   dG=float(p['phot_g_mean_mag'])-float(z['phot_g_mean_mag'])
   links[k].update(propagated_mas=math.hypot(dx,dy),dG=dG)
   if math.hypot(dx,dy)<5 and abs(dG)<.05:good=True
  if not z['pmra']and good and p.get('pmra'):
   z.update({s:p[s]for s in ['ra','dec','pmra','pmdec']});z['ref_epoch']='2016.0';links[k]['motion']='DR3'
  if not z['pmra']:links[k]['motion']='unknown'
  if not good or not z['pmra']:missing.append(k)
 return fields,links,missing
if __name__=='__main__':
 get()
 fields,links,missing=fields()
 print('Ambiguous or unknown motion',len(missing),missing)
 m.save(D/'crosswalk.json',links);publish('targets.csv',ids())
