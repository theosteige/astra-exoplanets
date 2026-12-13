"""Small archive excerpts for table-level checks in the portable note."""
from pathlib import Path
import csv,gzip,json,hashlib,shutil
D=Path('release/TOI-2215/checks')
S=Path('results/tic425561347')
fixtures=[('dr4_425561347_125','astrometry','source_id ref_epoch ra dec ra_error dec_error parallax parallax_error pmra pmra_error pmdec pmdec_error ruwe radial_velocity rv_nb_transits phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag phot_g_n_obs phot_bp_n_obs phot_rp_n_obs unreliable_g_photometry'),
          ('tic425_vari_rotation_modulation','rotation','source_id best_rotation_period num_segments best_rotation_period_fap')]
def write():
    manifest=[]
    ids={r['id']for r in csv.DictReader(open(D.parent/'inputs/field.csv'))}
    for key,name,names in fixtures:
        f=Path(f'data/gaia/{key}.csv.gz')
        m=json.loads(f.with_suffix('.gz.json').read_bytes())
        data=gzip.decompress(f.read_bytes())
        assert m['sha256'] in (hashlib.sha256(data).hexdigest(),hashlib.sha256(f.read_bytes()).hexdigest())
        q=list(csv.DictReader(data.decode().splitlines()))
        with (D/'scene'/(name+'.csv')).open('w') as out:
            w=csv.DictWriter(out,fieldnames=names.split(),lineterminator='\n',extrasaction='ignore')
            w.writeheader()
            for r in q:
                if r['source_id'] in ids:
                    assert not set(names.split())-set(r)
                    w.writerow(r)
        manifest.append(dict(saved=name+'.csv',**{k:m[k]for k in ['url','sha256','size','timestamp']}))
    (D/'scene/gaia_sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
    for name in ['scene/gaia.csv','scene/wide_refs.csv','lco/diff_inject.csv','lco/seeing.csv','lco/images.csv','lco/model_means.csv','companions/summary.csv','peers.csv']:
        p=S/name
        target=D/name;target.parent.mkdir(exist_ok=True,parents=True)
        if name=='scene/gaia.csv':
            with p.open()as f,target.open('w') as g:
                reader=csv.DictReader(f);w=csv.DictWriter(g,fieldnames=reader.fieldnames,lineterminator='\n')
                w.writeheader()
                w.writerows(r for r in reader if r['tic']=='425561347')
        else:shutil.copyfile(p,target)
if __name__=='__main__':write()
