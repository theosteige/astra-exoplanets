"""Copy the auditable trial-level public replay. No remote, catalog or photometry reads."""
from pathlib import Path
from geography import sha,read
import shutil,sys,os,json,importlib.metadata
ROOT=Path('portable')
def write(p,content):
    dst=ROOT/p;dst.parent.mkdir(exist_ok=True,parents=True);dst.write_bytes(content)
def include(p,name=None):
    p=Path(p);dst=ROOT/(name or p)
    assert not p.is_absolute()and '..'not in p.parts and p.is_file()
    dst.parent.mkdir(parents=True,exist_ok=True)
    if not dst.exists()or sha(p)!=sha(dst):shutil.copyfile(p,dst)
    if p.suffix=='.sh':dst.chmod(0o755)
def run():
    ROOT.mkdir(exist_ok=True)
    include('PORTABLE.md','README.md')
    for name in ['TEST_RULE.md','STATUS.md','run.sh','replay.py','replay_discovery.py','metadata.py','split.json','split.sha256','build.sh','phase_test.sh','regular_controls.log','scan_controls.log','protocol_control.log','clock_check.log','injection.log','injection.py','controls/injections_1_350_1.csv','tier.py','tier_run.py','tier_review.py','tier_forecast.py','preflight.log','campaign.py','release_audit.py','cross_basis.py','cross_scan.py','cross_review.py','proposal.py','proposal_forecast.py','proposal_review.py','proposal_run.py','shortlist.py','cross_basis/manifest.json','cross_controls.log','extra_alias.py','injection_2.log','controls/injections_2500_3100_2.csv','alternative.py','rolecheck.py','cache_index.py','cache_audit.py','build_package.py','PORTABLE.md']:
        include(name)
    for f in ['advanced_arxiv.py','advanced_proof.py','advanced_proof.log','controls/arxiv_positive.html.gz','controls/arxiv_positive.html.gz.meta','audit_public.log','prior_ledger.py','prior_ledger.csv','prior_inputs.csv.gz','prior_ledger.log','public_audit.py','report_sync.py','acquisition_diff.py','vetoes.py','official_arxiv.py','retry_archive.py','signed_recovery.py','signed_detector.csv','alternate_visits.csv','vetoes.log','summary.csv.gz','tier_all.csv.gz','tier_promising.csv','cross_summary.csv.gz','rolecheck_final.log','acquisition_diff.log','audit_forecasts.log','detector_rejections.csv','calibration.json','cross2.log','campaign.log','public_receipts.log']:
        if Path(f).is_file():include(f)
    if Path('tables/COMPLETE').exists():
        for f in Path('tables').iterdir():
            if f.is_file():include(f)
    for p in Path('cache_inventory').glob('*'):
        if p.is_file():include(p)
    for p,h in read('split.json')['sha256'].items():
        assert sha(p)==h,p
        include(p)
    for b in sorted(Path('priority').glob('*/scan.json')):
        # Public target records and local identifier-match receipts. Omit dynamic HTML,
        # detector cutouts, extracted time series, caches and duplicate science products.
        for file in ['scan.json','local_text.json','exofop.json','html_extract.txt','annex.json','scix.json','dr4_overview.json','arxiv_advanced.html.gz','arxiv_advanced.html.gz.meta']:
            q=b.parent/file
            if q.is_file():include(q)
    package=['numpy','scipy','pandas','astropy','requests','beautifulsoup4']
    write('requirements.txt',''.join(f'{k}=={importlib.metadata.version(k)}\n'for k in package).encode())
    for f in sorted(Path('reserve').glob('*_result.json')):
        test=read(f);g=test['source_id'];plan=Path(f'forecasts/{g}.json')
        assert sha(plan)==test['forecast']
        include(plan);include(plan.with_suffix('.sha256'));include(f);include(f.with_name(f'{g}_attempt.json'))
        record=read(plan)
        for key,h in record['hashes'].items():
            p=Path(key)
            if p.suffix in ['.py','.md','.cpp','.sh']or p.parts[0]in ['scores','checks','tier_checks','tier_excursions','cross_checks','proposal_checks','cross_basis','proposal_excursions','timing','cameras','excursions','scenes','cut_checks']or(p.parts[0]=='discovery'and p.suffix=='.json')or p.name.endswith('_extra.json')or (p.parts[0]=='priority'and (p.name in ['errors.log','scan_initial.json','arxiv_all_website.json','dr4_field.csv','tesscut_metadata.json']or p.name.startswith('arxiv_')or p.name.startswith('focused_')or p.name.startswith('dr4_vari_')))or p.parts[0].startswith(('detector_','tier_detector_','proposal_detector_'))or p.name in ['scix.json','dr4.json','arxiv_site.json','html_extract.txt','local_text.json','annex.json','gaia_focus.json','rationale.md','dr4_overview.json','simbad.csv','toi.csv','ps.csv','exofop.json','gaia_focus.json','scix.json','scix_lp.json','annex.json','gaia_focus.json','scan.json','arxiv_site.json','rationale.md','protocol_control.json.gz','clock_control.json.gz']:
                assert sha(p)==h,p
                include(p)
    manifest=ROOT/'SHA256SUMS'
    files=sorted(p for p in ROOT.rglob('*')if p.is_file()and p!=manifest and p.suffix not in ('.pyc','.so')and '.venv'not in p.parts)
    manifest.write_text(''.join(sha(p)+'  '+str(p.relative_to(ROOT))+'\n'for p in files))
    print('PACKAGED',len(files),sum(p.stat().st_size for p in files),sha(manifest))
if __name__=='__main__':run()
