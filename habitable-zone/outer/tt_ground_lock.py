"""Lock all inputs to the first ground-stage forecasts and their procedural plan."""
from tt_ground_controls import *
def run():
    dst=G/'lock.json'
    if dst.exists():raise FileExistsError('frozen')
    hist=json.loads((V/'lock.json').read_bytes())
    for f,v in hist['files'].items():assert sha(f)==v
    files=set(Path(f)for f in hist['files'])|{V/'lock.json'}
    files.update(Path(p)for p in ['tt_curves.py','tt_fit.py','tt_scan.py','tt_joint.py','tt_chop.py','tt_orbit.py','tt_orbit.cpp','tt_deg.py','tt_view.py','tt_shapecheck.py','tt_empirical.py','tt_fop1754.py','tt_instruments.py','tt_ground_controls.py','tt_ground_orbits.py','tt_ground_plan.py','tt_ground_lock.py','tt_long.py','tt_retry.py'])
    files.update(V/f for f in ['all.csv.gz','receipts.csv.gz','restored.csv','fop.json.gz','fop_final.json.gz','fits.csv','events.csv.gz','timing.csv','alternates.csv','empirical.csv','joint.csv','joint_term.csv','frequency_bounds.csv','chopping.csv','orbit_check.csv','examples.csv','examples_events.csv','inclined.csv','inclined_events.csv','limb.csv','metadata/fop_keys.json','metadata/instruments.json'])
    files.update(G/f for f in ['PLAN.md','model_list.csv','propagation.csv.gz','sources.json','parameters.json','predictions.csv.gz'])
    predictions=gzrows(G/'predictions.csv.gz')
    keys={(r['tic'],r['model'],r['n'])for r in predictions}
    assert len(keys)==len(predictions)==13012
    for r in predictions:
        assert abs(float(r['center_bjd'])-float(r['reference_bjd'])-float(r['offset_min'])/1440.)<1.e-9
    manifest=dict(timestamp=datetime.now(timezone.utc).isoformat(),phase='First lock. Forecast generated from TESS discovery flux before new ground dates, filenames or light-curve data. Only public target metadata and aggregate instrument and file counts projected. Require independent prior-art review and remote verification before metadata projection and a second code and source lock before ground data.',primary='TT088 sin0 vs both line and catalog',controls=['TT001 line','TT064 sin0'],n_predictions=len(predictions),files={str(p):sha(p)for p in sorted(files)})
    dst.write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    print(dst,sha(dst),'files',len(files)+1,'bytes',sum(f.stat().st_size for f in files))
if __name__=='__main__':run()
