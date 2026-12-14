"""RegTAP descriptions of potentially independent publisher releases only."""
from xm_archive import *
def run():
    base="rr.res_table NATURAL JOIN rr.resource WHERE ivoid LIKE 'ivo://cds.vizier/j/%' AND "
    for tag,terms in [('by_name',['Gliese 12 ','Gliese 12b','GJ 12 ','GJ 12b','GJ12 ','GJ12b','GJ 3512','GJ3512','TOI-1266','TOI1266','TOI-1685','TOI1685','LHS 3154','LHS3154','GJ 9773','GJ9773','GJ 463','GJ463','TOI-6251']),('small_dwarfs',['M dwarf','M-dwarf','late-type stars','M star','red dwarf','planet finder','Doppler planets','cold Jupiter','temperate planet'])]:
        clause=' OR '.join("1=ivo_nocasematch(res_title,'%"+u+"%')"for u in terms)
        rows=reg(tag,FIELDS,base+'('+clause+')',count=3150)
        if not rows:print('unavailable')
        time.sleep(2)
    p=reg('velocities',FIELDS,base+"(1=ivo_nocasematch(table_description,'%radial velocit%') OR 1=ivo_nocasematch(table_description,'%RVs%') OR 1=ivo_nocasematch(table_description,'%RV data%'))",count=7800)
    print('generic',len(p))
if __name__=='__main__':run()
