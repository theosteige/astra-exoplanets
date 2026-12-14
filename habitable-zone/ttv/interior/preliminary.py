"""Calendar-priority subsample for catalogue and object-key crossmatches only."""
from identity import *
def run():
 design=read(D/'design.csv');contr=read(D/'potential_controls.csv')[:25]
 x={r['KIC']:r for r in read(D/'cross.csv')}
 assert len(x)>=.96*(len(design)+len(contr))
 def clear(v):
  if v['KIC'] not in x:return False
  g=x[v['KIC']]
  return g['FlagCMD']=='Dwarf' and g['FlBinUnion']=='0' and float(g['RUWE']or 99.)<1.3 and g['TIC']and g['2MASS'] and g['GaiaDR3'] and float(v.get('weight') or 1)>0
 trial=[a for a in design if clear(a)]
 control=[a for a in contr if clear(a)]
 science=trial[:150]
 print('clean DR3 science',len(trial),'controls',len(control),'top',len(science))
 shortlist=control+science
 ids={v['KIC']for v in shortlist}
 meta={}
 for r in read(K/'ks.csv.gz'):
  if r['kepid']not in ids:continue
  meta[r['kepid']]=dict(KIC=r['kepid'],science=int(any(z['KIC']==r['kepid']for z in science)),ra=r['ra'],dec=r['dec'],kepmag=r['kepmag'],quarters=r['st_quarters'],tm=r['tm_designation'])
 assert len(ids)==len(meta)==len(shortlist)
 out=[meta[v['KIC']]for v in shortlist]
 for a,b in zip(out,shortlist):assert a['quarters']==b['st_quarters'].zfill(17)
 write(D/'pairs.csv',out)
if __name__=='__main__':run()
