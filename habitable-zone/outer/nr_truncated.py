"""Search the original producer field for signs of truncation. Return counts, never filenames."""
from nr_wave import *
def run():
    lock();names=LIST+['G 99-49'];who='target_name IN ('+','.join("'"+k+"'"for k in names)+')'
    for key,condition in [('trunc',"obs_creator_did LIKE '%TRUNCAT%'"),('final',"obs_creator_did LIKE '%S1D_FINAL%'")]:
        q="SELECT target_name,count(*) as n,count(distinct floor(t_min-0.5)) as nights FROM ivoa.ObsCore WHERE "+CRITERIA+" AND "+who+" AND t_min>=59945 AND "+condition+" GROUP BY target_name"
        a=getgroup('label_'+key,q)
        print(key,[(x['target_name'],x['nights'])for x in a],flush=True)
        time.sleep(1.4)
if __name__=='__main__':run()
