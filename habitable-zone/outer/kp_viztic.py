"""Identify unresolved bright stars via public aggregate TIC (no observational series)."""
from kp_schema import *
from nv_meta import BASE
def run():
    o=P/'aliases';o.mkdir(exist_ok=True)
    for x in read(P/'hosts.csv'):
        if x['tic']or x['role']=='calibration':continue
        f=o/(x['id']+'_tic.csv')
        if f.is_file():continue
        fields='TIC,RAJ2000,DEJ2000,HIP,2MASS,GAIA,pmRA,pmDE,Tmag'
        opts={'-source':'IV/39/tic82','-out':fields,'-out.max':'25','-c':f"{float(x['ra']):.7f} {float(x['dec']):+.7f}",'-c.rs':'180','Tmag':'<9'}
        d,b=get(BASE,opts,40)
        if d.get('status')!=200:print('failure',d.get('status'));return
        lines=[z for z in b.decode(errors='replace').splitlines()if z.strip()and not z.startswith('#')]
        if not lines or lines[0].split('\t')!=fields.split(','):print('schema',lines[:1]);return
        start=next(k for k,z in enumerate(lines)if re.fullmatch(r'[\s\-]+',z))
        tab=[dict(zip(fields.split(','),[s.strip()for s in z.split('\t')]))for z in lines[start+1:]]
        print(x['host'],len(tab),[(y['TIC'],y['Tmag'],y['HIP'])for y in tab],flush=True)
        if tab:write(f,tab);jwrite(f.with_suffix('.json'),dict(d,extracted=dig(f)))
        time.sleep(1.45)
if __name__=='__main__':run()
