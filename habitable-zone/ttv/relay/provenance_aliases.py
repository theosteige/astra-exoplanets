"""Compare official catalog identifiers. No time series or attachments."""
from design import *
def run():
 vals={};terms=read(D/'local.json')['terms']
 for k,t in index('identities.csv').items():
  p=D/'prior'/k/'target.json'
  assert digest(p)==read(Path(str(p)+'.meta.json'))['sha256']
  names=read(p)['basic_info']['star_names'].split(', ');alias=dict(TIC=t['TIC'],aliases=names,extra=list(dict.fromkeys(u for u in names if u not in terms[k])),dr4=next(e[9:]for e in names if e.startswith('Gaia DR4 ')))
  print(k,alias['dr4'],alias['dr4']==t['GaiaDR3'])
  vals[k]=alias
 assert len(vals)==6
 (D/'aliases.json').write_text(json.dumps(vals,indent=1)+'\n')
if __name__=='__main__':run()
