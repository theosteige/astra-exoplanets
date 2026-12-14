"""Holdout outcomes from verified results. Positive scores point in the forecast direction."""
from summarize import report
from freeze import D,load
def piece(x,fmt='.2f'):
 if x is None:return '—'
 return format(x,fmt).replace('-','−')
def tables(s):
 blocks=[]
 for title,cats in [('Dimming and alias forecasts',{'prospective dimming','interleaved shorter-period check'}),('Brightening controls',{'prospective brightening'}),('Positive controls',{'known positive'})]:
  block=['### '+title,'','| Target | Period in days | Events | Depth in ppm | PDC z | SAP z | Phase rank | Outcome |','|---|---:|---:|---:|---:|---:|---:|---|']
  for t in s['test_results']:
   if t['label']not in cats:continue
   k=t['KIC'];name=t['reference'] or f'KIC {k}'
   if k==3967326:name='Kepler-1792, '+('interleaved' if t['choice']==1004 else 'primary')
   z=t['z'];cov=t['covered'];failed=t['gates_failed']
   verdict='Insufficient coverage'if not cov else('Failed'if failed else 'Passed')
   depth='—'if t['depth']is None else piece(t['depth'],'.0f')+' ± '+piece(t['error'],'.0f')
   block.append('| '+' | '.join([name,piece(t['period'],'.5f'),str(t['n']),depth,piece(t['z']),piece(t['sap_z']),piece(t['p_phase'],'.5f'),verdict])+' |')
  blocks.append('\n'.join(block))
 return '\n\n'.join(blocks)
if __name__=='__main__':
 s=report()
 assert load(D/'summary.json')==s
 text=tables(s)
 if (D/'README.md').is_file():assert text in (D/'README.md').read_text()
 else:print(text)
