"""Re-read MAST PDC/SAP for the saved discovery-clock fits only."""
from compare import *
def main(files,modes):
 for f in files:
  x=json.loads(Path(f).read_text())['trial'];e=int(x['epic'])
  print('EPIC',e,'P',x['period'],flush=True)
  try:show(e,x,modes)
  except Exception as er:print('failure',e,repr(er)[:130],flush=True)
if __name__=='__main__':main(sys.argv[2:],sys.argv[1].split(','))
