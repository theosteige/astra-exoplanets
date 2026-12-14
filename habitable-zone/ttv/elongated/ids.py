"""Crosslink host and comparison Gaia parameters by position only."""
from alignment import *
def prepare():
 fields=read(D/'pairs.csv')
 z=json.loads((D/'cones.json').read_text())
 matched={r['KIC']:r for r in read(D/'cross.csv')}
 prev={v['source_id']:v for p in (D/'static').glob('dr3_*.csv')for v in read(p)}
 rows=[]
 for v in fields:
  k=v['KIC'];source=z[k][0];w=matched.get(k,{});tid=w.get('GaiaDR3')or source['source_id'];pr=prev.get(tid)
  match=sep(pr,source,2011.5)if pr else 999.
  rows.append(dict(**v,source_id=source['source_id'],GaiaDR3=tid,TIC=w.get('TIC',''),tic_tm=w['2MASS'],tm_ok=int(w['2MASS']==v['tm'].split()[-1]if v['tm']else False),kp_sep=sep(v,source,2000.),agreement=match,label='VizieR'if w else 'same ID by coordinates',pmra=source['pmra'],pmdec=source['pmdec'],ra16=position(source,2016.)[0],dec16=position(source,2016.)[1],G=source['phot_g_mean_mag']))
 print('2MASS discordant',[v['KIC']for v in rows if not v['tm_ok']])
 print('Near DR3+4',sum(r['agreement']<.5 for r in rows),'source count',len(rows))
 write(D/'identity.csv',rows)
if __name__=='__main__':prepare()
