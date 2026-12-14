"""Top 20 broad schedule-only priorities frozen for static characterization, no photometry."""
from identity import *
def run():
 pairs={v['KIC']:v for v in read(D/'pairs.csv')};pre=[]
 for r in read(D/'schedule.csv')[:20]:
  k=r['KIC'];v=pairs[k];assert v['tier']=='broad'
  pre.append(dict(KIC=k,science=1,ra=v['ra'],dec=v['dec'],kepmag=v['kepmag'],quarters=v['st_quarters'],tm=v['tm_designation']))
 write(D/'pilot.csv',pre)
if __name__=='__main__':run()
