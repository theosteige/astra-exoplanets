"""Catalog-only RegTAP census. No queries to underlying tables or systems."""
from xm_reg import *
FIELDS=['ivoid','res_title','table_name','table_description','nrows']
def run():
    # Limiting results to VizieR catalog metadata. nrows counts published rows and not nights.
    q="rr.res_table NATURAL JOIN rr.resource WHERE ivoid LIKE 'ivo://cds.vizier/j/%' AND "
    a=reg('priority',FIELDS,q+"("+ ' OR '.join("1=ivo_nocasematch(table_description,'%"+k+"%')"for k in ['maroon','IRD RV','infrared doppler','Subaru/IRD','IRD radial','HPF','IRD instrument','planet finder','HADES','CARMENES','SPIRou','HARPS-N','ESPRESSO','KPF'])+')',count=1200)
    if a:
        print('with counts',len([m for m in a if m['nrows']]))
    time.sleep(1.5)
    b=reg('general',FIELDS,q+"(nrows BETWEEN 34 AND 6000) AND ("+' OR '.join("1=ivo_nocasematch(table_description,'%"+k+"%')"for k in ['radial veloci',' RVs','RVs ','RV data','RV measurements','RV and act','doppler measurements','Doppler velocities','RV curve','RV time','RV series'])+')',count=8500)
    print('with counts',len([m for m in b if m['nrows']]))
if __name__=='__main__':run()
