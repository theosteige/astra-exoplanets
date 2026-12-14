"""Width and coverage diagnostics for the public ESO products in broad time bins."""
from nr_public import *
from co_query import query
def schema():
    lock();path=N/'product_schema.csv';m=path.with_suffix('.json')
    if not m.is_file():
        q="SELECT table_name,column_name,description FROM TAP_SCHEMA.columns WHERE column_name IN ('pro_catg','dp_cat','dp_catg','prodcatt','prodcatg','category','product_category','dp_product_type','process_software','procsoft','data_type','dataproduct_subtype','data_product_category')"
        d,x=query(q)
        if x:write(path,x);d.update(extracted=dig(path))
        jwrite(m,d)
    if path.exists():print([(x['table_name'],x['column_name'])for x in read(path)][:25],flush=True)
def run():
    lock()
    names=LIST+['G 99-49'];who='target_name IN ('+','.join("'"+k+"'"for k in names)+')'
    fields='target_name,dataproduct_subtype,obstech'
    for key,cut in [('through2024','t_min<60676.'),('since2025','t_min>=60676.')]:
        sql="SELECT "+fields+",count(*) as n,count(distinct floor(t_min-0.5)) as nights,min(em_min) as l0,max(em_min) as l1,min(em_max) as h0,max(em_max) as h1,min(em_xel) as n0,max(em_xel) as n1 FROM ivoa.ObsCore WHERE "+CRITERIA+" AND "+who+" AND t_min>=59945 AND "+cut+" GROUP BY "+fields
        a=getgroup('width_'+key,sql);print(key,len(a),a[:1],flush=True)
        if not a:break
        time.sleep(1.5)
if __name__=='__main__':schema();run()
