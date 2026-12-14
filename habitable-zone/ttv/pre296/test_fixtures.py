"""Synthetic and discovery-only unit checks. Never requests a test transit."""
from scoring import *
def fixture(label,tag='quality'):
 val=M[label][tag]['mean']
 return [dict(index=i,observed=A[i]+val[i]/1440,uncertainty=FLOOR[i],flag='',out=0,over=0)for i in range(len(S))]
def parse_test():
 schema='# J/ApJS/225/9/table3\nKOI\tN\ttn\tO-C\te_O-C\tf_O-C\tOut\tOver\n \t \td\tmin\tmin\t \t \t \n-\t-\t-\t-\t-\t-\t-\t-\n'
 valid=schema+'1422.05\t31\t1127.433\t3.00\t10.0\t \t0\t0\n'
 d=read_rows(valid,'1422.05');assert len(d)==1 and d[0]['index']==0
 for bad in [valid.replace('1422.05','1422.02'),valid.replace('31\t','30\t'),valid.replace('1127.433','1088.433'),valid.replace('1127.433','1150.433')]:
  try:read_rows(bad,'1422.05')
  except AssertionError:continue
  raise ValueError('Leaked row accepted')
def run():
 parse_test()
 out={}
 for k in M:
  u=score(fixture(k))
  out[k]=dict(status=u['status'],selected=u['primary']['selected'],gain=u['primary']['gain'],margin=u['primary']['margin'],signed=u['primary']['mirror'],criteria=u['criteria'],per_clock=[u[t]['gain']for t in ['clock_e','clock_f']],delete11=u['delete11']['gain'])
 assert out['a44']['status']=='nominal only'
 assert out['a49']['status']=='robust timing recovery only'
 assert all(out[k]['status']=='not recovered'for k in NULL+MIR+['a55'])
 assert score([])['status']=='insufficient coverage'
 assert score(fixture('a49')[:4])['status']=='insufficient coverage'
 v=fixture('a44')
 for k,flag,om in [(1,1,0),(2,2,0),(3,4,0),(4,32,0),(5,0,1)]:v[k].update(out=flag,over=om)
 _,_,z=masks(v)
 assert not z['primary'][1]and not z['primary'][4]and not z['primary'][5]
 assert z['primary'][2]and z['primary'][3]and not z['clean'][3]
 print(json.dumps(out,indent=1))
if __name__=='__main__':run()
