"""Supplemental static ExoFOP and Gaia catalogue metadata. No time series."""
from ct_meta import *
import gi_eb,time
def run():
    assert not (T/'allocation.json').exists()
    q=json.loads((T/'binary.json').read_bytes());src=q['gaiadr3.gaia_source']['ids']
    g=T/'gaia_extra.json';out=json.loads(g.read_bytes())if g.exists()else {}
    for k in [3,4]:
        n='gaiadr'+str(k)
        ids=src if k==3 else dict(src,**q.get(n+'.nss_two_body_orbit',{}).get('ids',{}))
        for table in (['vari_eclipsing_binary']if k==3 else ['gaia_source','vari_eclipsing_binary','nss_two_body_orbit']):
            key=n+'.'+table
            if 'rows'in out.get(key,{}):continue
            fields='source_id,ra,dec,ruwe,ipd_frac_multi_peak'if table=='gaia_source'else'source_id'
            query='SELECT '+fields+' FROM '+key+' WHERE source_id IN ('+','.join(sorted(ids.values()))+')'
            for j in range(2):
                try:
                    v=gi_eb.archive(query);v['ids']=ids
                    print(key,len(v['rows']),flush=True);out[key]=v;break
                except Exception as e:out[key]=dict(error=str(e)[:85]);print(key,str(e)[:55],flush=True)
                time.sleep(2.)
            g.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
            time.sleep(.33)
    # ExoFOP prior at approximately one third the published CTOI period
    # constitutes an extra clock to try, in both signs.
    p=Path('prior_art/55727842/exofop.json');b=json.loads(p.read_bytes())
    meta=json.loads((T/'metadata.json').read_bytes())['55727842'];assert sha(p)==meta['raw_sha256']
    obj={n['tic']:n for n in read(T/'objects.csv')}
    alt=next(x for x in b['planet_parameters']if x.get('per')=='5.491275526593951')
    r=next(z for z in read(T/'stars.csv')if z['tic']=='55727842')
    p0=float(alt['per']);h=.82*float(r['tau'])*24*p0**(1./3.)
    y=dict(obj[r['tic']],name='CTOI-55727842 alternative',id='CM031',primary='0',period=p0,epoch_bjd=alt['epoch'],hours=h,reported_hours=alt.get('dur'),reported_depth=alt.get('dep_p'),depth_basis='ExoFOP alternative',claims='Alternative public signal on same TIC')
    if 60.<num(alt.get('dep_p'))<150000.:y['depth_ppm']=alt['dep_p']
    else:y.update(depth_basis='primary depth reused')
    cat={z['CTOI']:z for z in read(H/'ref/exo_ctoi.dat')}
    eu={z['TIC']:z for z in read(H/'ref/eumemic_candidates_allsky.csv')}
    inputs=read(T/'clocks.csv')+[y]
    for x in inputs:
        a=cat.get(x['name'].replace('CTOI-',''),{})
        pp,ee=a.get('Period (days) Error',''),a.get('Transit Epoch (BJD) err','')
        if x['disp']=='eumemic':pp=eu.get(x['tic'],{}).get('P_err','')
        if x['id']=='CM031':pp,ee=alt['per_e'],alt['epoch_e']
        x.update(period_error=pp,epoch_error=ee)
    write(T/'local.csv',inputs)
if __name__=='__main__':run()
