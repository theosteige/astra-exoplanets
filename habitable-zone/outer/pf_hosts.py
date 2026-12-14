"""PFS and APF stars with sufficient published counts for two roles."""
from pf_inventory import *
from nv_guard import norm,vec,keynames,locate
from nv_roster import hz,K
CODES=['GJ687','HIP48714','GJ2056','HIP107772','HIP4845','174','186','260','836']
def stars():
    rows=read(F/'feng.csv')+read(F/'teske.csv')
    return {z.get('Name',z.get('TOI')):z for z in rows if z.get('Name',z.get('TOI'))in CODES}
def nearest(z,q):
    v=locate(z);w=locate(q)
    return np.linalg.norm(v-w)*206265 if v is not None and w is not None else 1.e6
def run():
    tab=stars()
    orig=read(Path('quiet/defaults.csv.gz'));objects={}
    for tag in CODES:
        z=tab[tag];p=[x for x in orig if abs(num(z['_RA'])-num(x['ra']))<.25 and nearest(z,x)<120]
        assert p and len({x['tic_id']for x in p})==1
        objects[tag]=p
    ids=','.join("'"+q[0]['tic_id']+"'"for q in objects.values())
    query='select hostname,tic_id,ra,dec,st_rad,st_mass,st_teff,st_rotp,st_lum,sy_pmra,sy_pmdec,sy_dist,sy_vmag,pl_name,pl_orbper,pl_rvamp,pl_rvamperr1 from pscomppars where tic_id in ('+ids+')'
    comp=nasa('composite',query)
    hosts=[];controls=[]
    for tag,p in objects.items():
        z=tab[tag];tic=p[0]['tic_id'];m=[q for q in comp if q['tic_id']==tic]
        assert m
        ref=[q for q in read(Path('quiet/refs.csv.gz'))if q['tic_id']==tic]
        par=lambda field:next((num(q[field])for q in p+m+ref if num(q[field])>0),np.nan)
        mass=par('st_mass');rad=par('st_rad');teff=par('st_teff')
        if not np.isfinite(rad+teff):rad=num(z.get('Rad'));teff=num(z.get('Teff'))
        j=0
        if np.isfinite(rad+teff):pi,pg,pm,po=hz(rad,mass,teff)
        else:pi=pg=pm=po=np.nan
        c=min(p,key=lambda q:num(q['pl_rvamperr1'],1000));e=num(c['pl_rvamperr1'])
        aperture='PFS'if tag not in ('GJ687','HIP48714')else 'APF'
        aliases=keynames(p[0])|{norm(z.get('Name',''))}|{norm(s)for s in z.get('AName',z.get('OName','')).split(', ')}
        if tag.isdigit():aliases.add('TOI'+tag)
        hosts.append(dict(id='p%02d'%len(hosts),tag=tag,host=p[0]['hostname'],tic=tic,gaia=p[0]['gaia_dr3_id'],ra=z['_RA'],dec=z['_DE'],aliases=' '.join(sorted(aliases-{''})),
            mass=mass,rad=rad,teff=teff,rot=par('st_rotp'),pin=pi,pgh=pg,pmax=pm,pout=po,ctrl=c['pl_name'],ctrl_error=e,at_mid_10=K(10,np.sqrt(pi*po),mass)/e,
            primary=aperture,claimed=z.get(aperture,z['Nrv']),published_total=z['Nrv']))
        controls.extend(p)
        print(tag,tic,teff,rad,round(pi,1),round(po,1),'published ratio',round(hosts[-1]['at_mid_10'],1))
    write(F/'hosts.csv',hosts);write(F/'controls.csv',controls)
if __name__=='__main__':run()
