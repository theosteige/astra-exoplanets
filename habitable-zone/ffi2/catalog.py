"""Gaia DR4 field metadata and cataloged variability only, with no epoch data or velocity access."""
from records import *
from math import hypot,radians,cos
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def tap(base,name,sql):
    b=fetch(base,name+'.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    if not b or b.lstrip().startswith(b'<'):return None
    j=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    return j
def circle(idx,quick=False):
    q,tic=coords(idx);g=q['source_id'];ra=float(q['ra']);dec=float(q['dec'])
    base=ROOT/str(tic);base.mkdir(exist_ok=True,parents=True)
    fields='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
    cond=f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.034))"
    result=tap(base,'dr4_field',f"SELECT TOP 5000 {fields} FROM gaiadr4.gaia_source WHERE {cond}")
    if not result:
        print('DR4 missing',idx,tic,flush=True);return
    for v in result:
        v['dist']=hypot((float(v['ra'])-ra)*cos(radians(dec)),float(v['dec'])-dec)*3600.
    result.sort(key=lambda x:x['dist'])
    target=result[0];ids=[v['source_id']for v in result if v['phot_variable_flag']=='VARIABLE'or v['dist']<6. or v['phot_variable_best_class']]
    variables=[(v['source_id'],round(v['dist'],2),v['phot_g_mean_mag'],v['phot_variable_best_class'])for v in result if v['source_id']in ids]
    out=dict(utc=utc(),tic=tic,idx=idx,target=target,n=len(result),nearest=result[1:6],variables=variables)
    print('DR4',idx,tic,'n',len(result),'closest',target['source_id'],round(target['dist'],3),'teff',target['teff'],'ruwe',target['ruwe'],'class',target['phot_variable_best_class'],'neighbors',[(round(v['dist'],2),v['phot_g_mean_mag'])for v in result[1:4]],'flags',variables[:6],flush=True)
    if ids and not quick:
        for field in ['vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates','vari_rotation_modulation']:
            hits=[];missing=False
            for j in range(0,len(ids),140):
                sql=f'SELECT TOP 500 * FROM gaiadr4.{field} WHERE source_id IN ('+','.join(ids[j:j+140])+')'
                v=tap(base,f'dr4_{field}_{j}',sql)
                if v is None:missing=True
                else:hits+=v
            out[field]=dict(rows=hits,incomplete=missing)
            if hits or missing:print('DR4',idx,tic,field,'incomplete',missing,[(v.get('source_id'),v.get('frequency'),v.get('period'))for v in hits[:12]],flush=True)
    coverage=fetch(base,'tesscut_metadata.json','https://mast.stsci.edu/tesscut/api/v0.1/sector',dict(ra=f'{ra:.8f}',dec=f'{dec:.8f}'))
    if coverage:
        out['geometry']=sorted([int(v['sector'])for v in json.loads(coverage)['results']]);print('COVERAGE',idx,tic,out['geometry'],flush=True)
    (base/('dr4_overview.json' if quick else 'dr4.json')).write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':
    quick=sys.argv[1]=='quick'
    for idx in map(int,sys.argv[2 if quick else 1:]):circle(idx,quick)
