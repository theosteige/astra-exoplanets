"""Scenarios from schedules and catalog metadata. No archival light curves or performance columns."""
from aliases import *
from scipy.special import ndtr,gammainc
import itertools
def ground(d):
 T=d.tmag.to_numpy();R=d.rad.to_numpy();m=d.mass.to_numpy()
 # Weather and quality losses and partial-event windows are folded into effective durations.
 obs=d.npts.to_numpy()*13/86400.
 h=obs*.75
 # I~T is only a color approximation. Use a range of depths and floors.
 sigma=1100.*np.maximum(.6,10**(.285*(T-13.)))
 u=T-14.;b=np.abs(d.gb.to_numpy())
 beta=np.array(json.loads((D.parent.parent/'ffi/frontier_proposal.json').read_text())['beta'])
 norm=np.exp(np.column_stack([u*0+1,u,np.maximum(0,u)**2,(b<22),(b<12),d.north.to_numpy()/np.maximum(d.n.to_numpy(),1),d.dec.to_numpy()<-50])@beta)
 norm=np.maximum(330.,norm)
 reserve=19.*(d.total.to_numpy()+d.n111.to_numpy()*.24)
 return sigma,norm,h,reserve
def expected(d,training,test,sigma,noise,mode):
 R=d.rad.to_numpy();m=d.mass.to_numpy()
 y=np.zeros((3,2,len(d)))
 for j,(radius,eta)in enumerate([(1.18,.080),(1.48,.070),(1.87,.05),(2.30,.025)]):
  for f in (.045,.16,.31,.50,.69,.84,.955):
   p=d.p_venus.to_numpy()*(d.p_mars.to_numpy()/d.p_venus.to_numpy())**f
   geo=.00465047*(R+.0091577*radius)/(m*(p/365.25)**2)**(1./3.)
   dur=1.8149*R*(p/m)**(1/3)*.80
   depth=(.0091577*radius/R)**2*1.e6
   z=depth*np.sqrt(training*dur/p)/sigma
   r=depth*np.sqrt(test*dur/p)/noise
   # 15 percent information loss for exposure shape and finite local trend windows.
   z*=.85;r*=.85
   cov=gammainc(3,training/p)*gammainc(2,test/p)
   for i,q in enumerate([1.5,1.,.7]):
    # Smooth transition reflects calculation uncertainty, neither a detection threshold nor a calibrated completeness function.
    pr=ndtr(np.log(z/(7.5*q))/.32)*ndtr(np.log(r/(5.5*q))/.32)*cov
    y[i,int(radius>1.6)]+=eta*geo/7.*pr
 a=d.copy();v=d.p_venus.to_numpy()*1.32;dur=1.8149*R*(v/m)**(1./3.)*.80
 a['sn16']=.85*(.0091577*1.6/R)**2*1.e6*np.sqrt(training*dur/v)/sigma
 a['sn24']=a.sn16*2.25
 a['snTest16']=.85*(.0091577*1.6/R)**2*1.e6*np.sqrt(test*dur/v)/noise
 a['snTest24']=a.snTest16*2.25
 a['sigma_hour_ppm']=sigma;a['other_hour_ppm']=noise;a['training_days']=training;a['reserve_days']=test
 a['rocky']=y[1,0];a['small']=y[1,1];a['low']=y[0].sum(axis=0);a['nominal']=y[1].sum(axis=0);a['high']=y[2].sum(axis=0)
 a['weight']=(a.rocky*1.7+a.small)*np.where(a.gb.abs()<14,.73,1.)*np.where(a.ruwe>1.2,.86,1.)*(1+.2*(a.nL>0))*(1+.2*(a.rad<=.25))/np.maximum(1.,training/12.)**.26
 a['mode']=mode;return a.sort_values('weight',ascending=False)
def summary(tag,a):
 print(tag,len(a),sum(a.rad<.25),round(a.npts.sum()/1e6,2)if 'npts'in a else 0,np.round([a.rocky.sum(),a.small.sum(),a.low.sum(),a.nominal.sum(),a.high.sum()],6),np.round([a.sn16.median(),a.sn24.median(),a.snTest24.median()],2),int(sum((a.sn24>6.)&(a.snTest24>4.))),flush=True)
def run():
 d=matches();s,n,h,r=ground(d)
 a=expected(d,h,r,s,n,'NGTS')
 print('Counts N small near survey rows in millions, expected rocky small low mid high, med z16/24/test24, z24>6 test>4')
 for c in (40,100,160,220,300,410,len(a)):summary('NGTS',a.iloc[:c])
 summary('NGTS R<0.25',a[a.rad<.25]);summary('NGTS R>=0.25',a[a.rad>=.25])
 summary('TESS-first',expected(d,r,h,n,s,'TESS'))
 print(a[['source_id','key','tmag','rad','p_venus','sn16','sn24','snTest16','snTest24','nominal','nL','total']].head(10).round(4).to_string(index=False))
 a.to_csv(D/'potential.csv',index=False,float_format='%.12g')
 print('Total observations',int(a.npts.sum()),'if 180-second bins',int(a.npts.sum()*13/180*15),'bytes uncompressed',flush=True)
if __name__=='__main__':run()
