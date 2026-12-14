from evidence import *
def show(k):
 r,_=allocation();v=r[k];s=load(BASE/'scan'/f'{k}.json')
 x=prepare(k)
 print('KIC',k,'TIC',v['TIC'],'T',v['T'],'R',v['R'],'neighbors',v['fraction4'],v['fraction8'],'duration',v['duration'])
 for label in ['dip','bright']:
  t=s[label][0];events=observations(x,t);a=measure(events)
  print(label,*[round(t[v],4)for v in ['P','E','rank','loo','depth']],{j:round(z,2)for j,z in a.items()if j in 'events quarters positive nominal safe_z sap_z oddeven loo loq median largest'.split()})
  print('events',[(z['q'],round(z['signal'],1),round(z['t'],2))for z in sorted(events,key=lambda r:-abs(r['signal']))[:6]])
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):show(k)
