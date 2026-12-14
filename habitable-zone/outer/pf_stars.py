"""Star-level stellar parameters and aggregate counts only. No observations or dates."""
from pf_inventory import *
from nv_meta import BASE
SETS={'feng':('J/ApJS/250/29/table1',11,'Name,OName,SpT,Mass,Plx,Vmag,APF,H1,H2,Keck,PFS,Soph,Nrv,_RA,_DE'),
      'teske':('J/ApJS/256/33/table1',15,'TOI,TIC,AName,Teff,Rad,Mass,Lum,Nrv,_RA,_DE')}
def run():
    for tag,(path,n,labels)in SETS.items():
        f=F/(tag+'.csv')
        if f.exists():continue
        fields=labels.split(',')
        m,b=get(BASE,{'-source':path,'-out':labels,'-out.max':str(n+1)},45)
        if m.get('status')==429:raise RuntimeError('rate limit')
        if m.get('status')!=200:print('failed',tag,m.get('status'));continue
        lines=[x for x in b.decode(errors='replace').splitlines()if x.strip()and not x.startswith('#')]
        assert lines[0].split('\t')==fields
        left=next(k for k,t in enumerate(lines)if re.fullmatch(r'[\-\s]+',t))+1
        tab=[]
        for line in lines[left:]:
            z=[x.strip()for x in line.split('\t')];assert len(z)==len(fields)
            tab.append(dict(zip(fields,z)))
        assert len(tab)==n
        write(f,tab);jwrite(f.with_suffix('.json'),dict(m,extracted=dig(f)));time.sleep(1.3)
        print(tag,[(z.get('Name',z.get('TOI')),z['Nrv'],z.get('PFS',''),z['Mass'])for z in tab],flush=True)
if __name__=='__main__':run()
