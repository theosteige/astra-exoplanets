"""Ancillary TDV/TPV and flag metadata for discovery events only."""
from acquire import *
def run():
 lk=check();permitted=['3444.02','1422.04','1422.05','2529.02']
 assert set(permitted)<=set(lk['allowed'])
 b=fetch('shape.tsv',V,{'-source':lk['source'],'-out':'KOI,N,tn,TDV,e_TDV,f_TDV,TPV,e_TPV,f_TPV','-out.max':'unlimited','KOI':','.join(permitted),'tn':lk['discovery']})
 assert b and b'#ERROR'not in b
 s=read('shape')
 for k in ['KOI','N','tn','TDV','e_TDV','TPV','e_TPV']:s[k]=pd.to_numeric(s[k],errors='coerce')
 assert (s.tn<1090).all()
 d=pd.read_csv('discovery.csv').merge(pd.read_csv('flags.csv'),validate='1:1')
 v=d[d.KOI.isin(list(map(float,permitted)))]
 x=v.merge(s,on=['KOI','N','tn'],validate='1:1');assert len(x)==len(v)==len(s)
 x.to_csv('flag_audit.csv',index=False)
 print(x[x.KOI.eq(3444.02)][['N','O-C','e_O-C','TDV','e_TDV','TPV','e_TPV','Out']].round(4).to_string(index=False))
if __name__=='__main__':run()
