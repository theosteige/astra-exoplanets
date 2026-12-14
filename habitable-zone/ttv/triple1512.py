"""Kepler-1512 stellar-scale falsification from a resolved triple model.
Source values drawn from Tables 1, 3, 4, 5 and 6 in 2024MNRAS.534..575.
https://arxiv.org/abs/2409.02223 and https://academic.oup.com/mnras/article/534/1/575/7754175
No individual timing event appears in the external stellar metadata used here.
"""
from census import *
def run():
 star={'A':(4756.,.737,.772,1.,13.40),'B':(3881.,.737*.745,.550,0.,3.75),'C':(3701.,.737*.618,.469,0.,2.47)}
 f=next(v for v in load('singles/stress.json')if v['koi']==3497.01)
 v=next(u for u in f['cases'][0]['attempts']if u['seed_name']=='mass3')
 s=pd.read_csv('singles/roster.csv');w=s[s.KOI.eq(3497.01)].iloc[0];out={}
 for label,(t,r,m,ph,ins)in star.items():
  L=r**2*(t/5772.)**4
  low,rg,mg,high=hz([t],[L],[m]).ravel()
  p=v['period'];a=(m*(p/365.256)**2)**(1/3)
  mu=v['mass']*m/w.M
  # Independent check using Table 6 flux of known b at 20.36 days.
  y=ins*(p/w.koi_period)**(-4/3)
  out[label]=dict(T=t,R=r,M=m,L=L,known_host_weight_table5=ph,trial_period=p,trial_mass_ratio_scaled=mu,flux=L/a**2,flux_at_p_from_table6=y,optimistic=[low,high],conservative=[rg,mg],in_optimistic=bool(low<=p<=high),known_primary_timing_allowed=bool(ph>0))
  print(label,round(mu,2),round(L/a**2,3),round(y,3),np.round([low,rg,mg,high],2))
 src=load(P/'k1512_triple.html.meta.json')
 if (P/'k1512_triple.html').exists():assert src['sha256']==digest(P/'k1512_triple.html')
 save(SPATH/'triple1512.json',dict(source=src,tables=[1,3,4,5,6],note='Use the published relative host weights only as rounded conditional values. The stellar sensitivity rescales fixed mass ratios. It is not a precision mass posterior.',source_KIC=8424002,reference_model=dict(M=w.M,R=w.R,T=w['T'],P_in=w.P_in,P_out=w.P_out),models=out))
SPATH=Path('singles')
if __name__=='__main__':run()
