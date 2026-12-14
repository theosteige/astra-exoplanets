"""Strict aggregate counts by nontruncated producer name. Public products only."""
from nr_truncated import *
def run():
    lock();names=LIST+['G 99-49'];who='target_name IN ('+','.join("'"+k+"'"for k in names)+')'
    for key,period in [('all','t_min>=59945.'),('late','t_min>=60676.')]:
        fields='target_name,instrument_name,obs_collection'
        q="SELECT "+fields+","+COL+" FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' AND calib_level>=2 AND instrument_name in ('HARPS','NIRPS') AND "+STRICT+" AND "+who+" AND "+period+" AND obs_creator_did IS NOT NULL AND obs_creator_did NOT LIKE '%TRUNCAT%' GROUP BY "+fields
        a=getgroup('clean_'+key,q)
        print(key,[(x['target_name'],x['instrument_name'],x['nights'],round(num(x['span'])))for x in a],flush=True)
        time.sleep(1.3)
if __name__=='__main__':run()
