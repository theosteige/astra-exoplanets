"""Inspect public ZTF DR24 Objects schema but no objects."""
from zx_schema import *
CAT='ztf_objects_dr24'
def describe():
    if CAT not in {r['table_name']for r in read(Z/'catalogues.csv.gz')}:raise ValueError('unlisted metadata')
    fields='column_name description unit datatype'.split();sql="SELECT "+','.join(fields)+" FROM TAP_SCHEMA.columns WHERE table_name='"+CAT+"'"
    a=look('fields',sql,fields)
    print([(r['column_name'],r['description'][:69])for r in a if r['column_name']in ['oid','ra','dec','field','filtercode','fid','ngoodobsrel','nobsrel','nobs','ngoodobs','filterid','ccdid','qid','rcid']])
if __name__=='__main__':describe()
