"""Check all Gaia targets inside 42 arcseconds plus flagged variables for DR4 candidates or eclipsers."""
from catalog import *
def focus(i):
    row,tic=coords(i);p=ROOT/str(tic);df=pd.read_csv(p/'dr4_field.csv',dtype={'source_id':str})
    dist=np.hypot((df.ra-float(row['ra']))*cos(radians(float(row['dec']))),df.dec-float(row['dec']))*3600
    ids=sorted(set(df.source_id[(dist<=42.)|(df.phot_variable_flag=='VARIABLE')|df.phot_variable_best_class.notna()]))
    assert row['source_id']in ids
    result=dict(tic=tic,ids=ids,utc=utc())
    for k in ['gaia_exoplanet_candidates','vari_eclipsing_binary','vari_planetary_transit','vari_rotation_modulation']:
        outcomes=[];ok=True
        for first in range(0,len(ids),110):
            sql=f'SELECT source_id FROM gaiadr4.{k} WHERE source_id IN ('+','.join(ids[first:first+110])+')'
            csvdata=tap(p,f'focused_{k}_{first}',sql)
            if csvdata is None:ok=False;continue
            f=p/f'focused_{k}_{first}.csv';assert f.read_text().strip().splitlines()[0]=='source_id'
            outcomes+=csvdata
        result[k]=dict(complete=ok,rows=outcomes)
        print('DR4_FOCUS',tic,k,len(ids),ok,outcomes[:6],flush=True)
        if k=='vari_rotation_modulation'and outcomes:
            for j,v in enumerate(outcomes[:6]):
                entry=tap(p,'rotation_source_'+v['source_id'],f"SELECT * FROM gaiadr4.vari_rotation_modulation WHERE source_id={v['source_id']}")
                if entry:print('rotation',v['source_id'],{key:value for key,value in entry[0].items()if 'period'in key and not 'error'in key},flush=True)
    result['end']=utc()
    (p/'gaia_focus.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):focus(i)
