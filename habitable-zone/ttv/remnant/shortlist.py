"""Local mission archive cross-checks and aliases. Instrument measurements forbidden."""
from identity import *
WATCH='6036286 8282651 9411412 9114614 9458266'.split()
def run():
 lookup={v['KIC']:v for v in read(D/'identity.csv')}
 aliases={};hits={}
 koi=read(D/'all_kois.csv');ps=read(D/'all_ps.csv')
 tce=[v for v in read(K/'tce.csv.gz')if v['kepid']in WATCH];write(D/'tce.csv',tce)
 for k in WATCH:
  r=lookup[k];a=[v for v in koi if v['kepid']==k];p=[v for v in ps if v['tic_id']=='TIC '+r['TIC']]
  assert a and len(p)==sum(v['koi_disposition']=='CONFIRMED'for v in a)
  t=[k,'KIC '+k,'KIC'+k,'TIC '+r['TIC'],'TIC'+r['TIC'],r['GaiaDR3'],r['tic_tm'],r['tic_tm'].lstrip('J')]
  for h in a:
   ko=str(int(h['kepoi_name'].split('.')[0][1:]));t.extend(['KOI-'+ko,'KOI '+ko,h['kepoi_name']])
   if h['kepler_name']:t.append(h['kepler_name'].split()[0])
  aliases[k]=list(dict.fromkeys(t))
  hits[k]=dict(archive='NASA local KI/TCE/PS',KOI=[(v['kepoi_name'],v['koi_disposition'],v['koi_period'])for v in a],PS=[(v['pl_name'],v['pl_orbper'])for v in p],TCE=[v['tce_period'] for v in tce if v['kepid']==k])
 save(D/'local.json',dict(terms=aliases,hits=hits))
if __name__=='__main__':run()
