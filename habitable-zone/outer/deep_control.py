"""Diagnostic after the eight registered tests. Evaluate alternate catalog epochs without a time search."""
from deep_lock import setup,test,scorer,D,H,lb
from common import np,pd
from types import SimpleNamespace
def run():
 setup();trial,visits,doc,h,g=test.readlock();data=pd.read_csv('catalog.csv');out=[]
 for c in trial[trial.type=='control'].itertuples(index=False):
  sel=visits[visits.clock==c.clock].copy();(a,b,sc),used=test.series(c,sel,doc)
  original=test.row(c);mask=(data.tic==c.tic)&(abs(data.p/c.p-1)<.003)&data.e.notna()
  for row in data[mask].itertuples(index=False):
   alt=SimpleNamespace(**vars(original));alt.epoch=row.e;alt.p=row.p
   sel['cycle']=np.rint((sel.BJD_TDB-2457000.-row.e)/row.p).astype(int)
   shift=(row.e+row.p*sel.cycle+2457000.-sel.BJD_TDB)*1440.
   p=test.evaluate(scorer.declared(a,alt,sel),alt);r=test.evaluate(scorer.declared(sc,alt,sel),alt)
   out.append(dict(tic=c.tic,host=c.host,used=used,ephemeris=row.source,P_alt=row.p,BJD0=row.e+2457000.,median_shift_min=shift.median(),test_n=p.get('nvis'),z=p.get('zc'),fixed_gain=p.get('dln_fixed'),raw_z=r.get('zc'),raw_gain=r.get('dln_fixed')))
 q=pd.DataFrame(out);q.to_csv(D/'control_diagnostic.csv',index=False)
 print(q.round(4).to_string(index=False))
if __name__=='__main__':run()
