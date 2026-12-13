"""Assemble reference tables used in the standalone research note."""
import hashlib,shutil,json,sys,re,zipfile
import pandas as pd,numpy as np
from pathlib import Path
H=Path('results/tic425561347')
D=Path('release/TOI-2215')
P=D/'checks'
R=Path('ref/prior_scan')
def take(src,rel):
    assert src.is_file(),src
    dst=P/rel
    dst.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(src,dst)
def main():
    for pattern in ['eclipses/cmp_425561347_pdc.csv','rv.csv','chiron/epochs.csv','chiron/lines/*summary.csv','mass/summary*.csv',
      'shapes/*_1.csv','flagged/coverage.csv','flagged/diagnostics.csv','scene/checktimes.csv','scene/wide_control.csv',
      'scene/wide_inject.csv','scene/inner_control.csv','scene/wise_B.csv','scene/infrared.csv','colours/limits.csv',
      'colours/response.csv','colours/camera.csv','colours/sources.json','lco/diff_groups.csv','lco/diff.csv','leo_gp.csv',
      'leo_residual.csv','replay.csv','survey/stats.csv','phase/scores*.csv','phase/times_pdc_rot_free_6.csv','phase/aliases.csv',
      'priority/files.csv','priority/mast.csv','priority/searches.json','priority/radius.tsv','priority/brno.csv',
      'priority/fulltext_index.csv','priority/simbad.csv','followup/complete.csv','followup/schedule_source.txt',
      'followup/tess_pointings.csv','followup/windows_*.csv','fast/depths.csv']:
        files=list(H.glob(pattern))
        assert files,pattern
        for f in files:take(f,f.relative_to(H))
    take(Path('results/bright/external/rv_gaia_425561347.csv'),'mass/gaia.csv')
    c=pd.read_csv(H/'chiron/orderboot.csv')
    pd.DataFrame([dict(n=len(c),delta=float(c.delta.median()),std=float(c.delta.std()))]).to_csv(P/'chiron/velocity.csv',index=False)
    for f in ['2215_plan','2215_controls','2215_flagged_plan','2215_skymapper','2215_validation2','2215_validation3','wide_search']:
        take(Path('reports')/(f+'.md'),'protocols/'+f+'.md')
    for name in ['ps.csv','nasa.csv']:
        take(R/'2215'/name,'priority/'+name)
    def meta(p):
        f=p.with_suffix(p.suffix+'.meta')
        v=json.loads(f.read_bytes())
        assert hashlib.sha256(p.read_bytes()).hexdigest()==v['sha256']
        return dict(file=p.name,**v)
    x=[meta(R/'2215'/name)for name in ['ps.csv','nasa.csv','exofop.json','exofop.html','arx_0.html','arx_1.html',
      'simbad.csv','brno.pdf','vizier.cfa.harvard.edu.radius.tsv','mast.json']+[f'oa_full_{j}.json'for j in range(5)]]
    for key in ['skyvultur_2215.md','colin_2215.json']:
        p=R/key
        q=json.loads(p.with_suffix(p.suffix+'.ghmeta').read_text())
        x.append(dict(file=key,url=q['display_url'],sha256=hashlib.sha256(p.read_bytes()).hexdigest(),git_blob=q['sha']))
    for key in ['h24033274_README.md','h24033274_exoplanets_zenodo.zip']:
        p=R/key
        x.append(dict(file=key,url='https://doi.org/10.5281/zenodo.24033274',sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    (P/'priority/manifest.json').write_text(json.dumps(x,indent=1))
    with zipfile.ZipFile(R/'h24033274_exoplanets_zenodo.zip')as z:
        records=[]
        for n in z.namelist():
            b=z.read(n)
            found=len(re.findall(rb'(?<![0-9.])14\.24[0-9]{1,}',b)) if n.endswith(('.py','.json','.csv','.txt','.md')) else None
            records.append(dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),text_number_matches=found))
        pd.DataFrame(records).to_csv(P/'priority/hcompany_manifest.csv',index=False)
    for name in ['bins.csv','visit_data.json','visits.html']:
        shutil.copyfile(Path('figures/toi2215')/name,D/'figures'/name)
    for nm in ['catalog_TCE','catalog_archive','catalog_external','catalog_gaia','catalog_vsx']:
        f=H/(nm+'.csv')
        if f.is_file()and f.stat().st_size<250000:take(f,'priority/'+f.name)
    print('Evidence tables',len(list(P.rglob('*.*'))))
if __name__=='__main__':main()
