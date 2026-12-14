"""Static source metadata and public planet claims only. No observational products."""
from sp_guard import *
import tt_public,tt_reports
PROPOSE='GJ3877 GJ1103 PM_J09553-2715 Gl299 PM_J18482+0741 GJ4274 Gl699 Gl436 GJ1154'.split()
PUBLIC=SP/'public'
def roster():
    a={z['target_name']:z for z in read(SP/'guard.csv')}
    return [a[name]for name in PROPOSE]
def fetch(name,endpoint,attrs):
    f=PUBLIC/(name+'.csv.gz');note=PUBLIC/(name+'.json')
    if note.exists():
        if f.exists()and dig(f)==raw(note)['extracted']:return read(f)
        return []
    d,b=get(endpoint,attrs,65);a=[]
    if d.get('status')==429:raise RuntimeError('service cooldown')
    if d.get('status')==200 and b and not b.lstrip().startswith(b'<'):
        a=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if a:f.write_bytes(gzip.compress(b,mtime=0));d.update(extracted=dig(f))
    jwrite(note,d);print(name,d.get('status'),len(a),flush=True)
    return a
def orbital():
    col=('hostname,tic_id,hd_name,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_vmag,sy_gaiamag,'
          'st_mass,st_masserr1,st_rad,st_raderr1,st_teff,st_tefferr1,st_rotp,pl_name,pl_orbper,pl_orbpererr1,'
          'pl_tranmid,pl_orbtper,pl_orbeccen,pl_orblper,pl_bmasse,pl_bmasseerr1,pl_bmassprov,pl_rvamp,pl_rvamperr1,pl_rvamperr2,'
          'rv_flag,tran_flag,ttv_flag,sy_pnum,pl_refname,default_flag')
    cond=' OR '.join('(ra between %.7f and %.7f AND dec between %.7f and %.7f)'%(num(x['ra16'])-.15,num(x['ra16'])+.15,num(x['dec16'])-.1,num(x['dec16'])+.1)for x in roster())
    z=fetch('models',TAPURL,dict(query='SELECT '+col+' FROM ps WHERE '+cond,format='csv'))
    print([(r['pl_name'],r['tic_id'],r['pl_orbper'],r['pl_rvamp'])for r in z if r['default_flag']=='1'],flush=True)
def astrometry():
    names='source_id ref_epoch ra dec parallax parallax_error pmra pmdec phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude astrometric_excess_noise unreliable_astrometry phot_variable_flag'.split()
    available={r['column_name']for r in read('../refs/gaia_fields/gaia_source.csv')}
    names=[k for k in names if k in available]
    assert 'ruwe'in names and 'source_id'in names
    ids=','.join(x['source_id']for x in roster())
    qry='SELECT '+','.join(names)+' FROM gaiadr4.gaia_source WHERE source_id IN ('+ids+')'
    a=fetch('dr4','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=qry))
    print([(x['source_id'],x['ruwe'])for x in a],flush=True)
def tags():
    f=PUBLIC/'claims.json';out=raw(f)if f.exists()else {}
    for x in roster():
        for tic in x['tic'].split():
            if tic in out:continue
            try:
                report=tt_public.project(tic)
            except Exception as err:
                print(tic,type(err).__name__,flush=True)
                if '429'in str(err):return
                continue
            out[tic]=dict(target_name=x['target_name'],**report);jwrite(f,out)
            print(tic,x['target_name'],report['tois'],report['ctois'],report['files'],[r['per']for r in report['planet_parameters']][:7],flush=True)
            time.sleep(1.5)
    names=[]
    for x in roster():
        for tic in x['tic'].split():
            aliases=sorted({x['target_name'],*out.get(tic,{}).get('host','').split(', ')})
            names.extend(dict(tic=tic,name=n)for n in aliases if n)
    write(PUBLIC/'objects.csv',names)
    if not(PUBLIC/'reports.json').exists():
        tt_reports.V=PUBLIC
        tt_reports.run()
if __name__=='__main__':
    protect();PUBLIC.mkdir(exist_ok=True);orbital();astrometry();tags()
