"""Select the 2016.0 coordinates of the exact Gaia DR3 source in Gaia/Kepler catalog crossmatch."""
from alignment import *
def prepare():
 c=json.loads((D/'cones3.json').read_text());fields=read(D/'pairs.csv')
 assert len(fields)==len(c)==12
 matched={r['KIC']:r for r in read(D/'cross.csv')};rows=[];failed=[]
 for v in fields:
  k=v['KIC'];source=c[k][0];w=matched[k];tid=w['GaiaDR3'];same=source['source_id']==tid
  if not same:failed.append(k)
  rows.append(dict(**v,source_id=source['source_id'],GaiaDR3=tid,TIC=w['TIC'],tic_tm=w['2MASS'],tm_ok=int(w['2MASS']==v['tm_designation'].split()[-1]if v['tm_designation']else False),kp_sep=sep(v,source,2000.),agrees=int(same),label='DR3-lite vs Gaia-Kepler',pmra=source['pmra'],pmdec=source['pmdec'],ra16=position(source,2016.)[0],dec16=position(source,2016.)[1],G=source['phot_g_mean_mag'],photclass=w['PhotVClass']))
 print('2MASS discordant',[v['KIC']for v in rows if not v['tm_ok']])
 print('DR3 ID disagreements',failed)
 write(D/'identity.csv',rows)
if __name__=='__main__':prepare()
