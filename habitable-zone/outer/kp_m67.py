from kp_hosts import *
from nv_guard import vec
near=[(211418902,46305452,604942879467202816,133.0417283,11.9246778),(211420214,437039297,604924088985646720,132.8199581,11.9442886),(211424321,46305366,604971711583008128,132.8434793,12.0048191)]
checks=[]
for name in ['kpf/hosts.csv','pfs/hosts.csv']:
 z=read(Path(name))
 for e,t,g,a,b in near:
  sep=[float(np.degrees(np.arccos(np.clip(sky(x)@vec(a,b),-1.,1.)))*3600.)for x in z]
  j=int(np.argmin(sep));checks.append(dict(roster=name,epic=e,tic=t,gaia=g,ra=a,dec=b,nearest=z[j]['host'],sep=sep[j],tic_match=int(any(norm(x['tic'])=='TIC'+str(t)for x in z))))
print([(x['roster'],x['epic'],x['nearest'],round(x['sep']))for x in checks]);write(P/'m67.csv',checks)
