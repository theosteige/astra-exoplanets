"""Freeze aggregate feasibility and only the old D peak statistics needed to substantiate exclusions."""
from dp_mask import *
def supporting():
    p=DP/'supplement';p.mkdir(exist_ok=True)
    if (p/'ledger.json').exists():raise ValueError('sealed')
    requests={
      'co':('coralie/peaks.csv','label rank P A mass raw_z nights',lambda x:x['label'].startswith('c02')),
      'co_power':('coralie/geometry.csv','host role instrument stress n nights z10med z3med span',lambda x:x['host']=='HD115617'),
      'co_test':('coralie/availability.csv','host inst n nights direct prior oldnight eligible groups',lambda x:x['host']=='HD115617'),
      'dace':('../rv_coord/reports/dace_espresso_coord_inventory.csv','cluster_id target_name target_catname n_esp_spec n_esp_nights esp_span_d',lambda x:x['target_catname']=='61 Vir'),
      'hwo':('sporeshwo/table6.csv','HD Signal Per Class',lambda x:x['HD']=='115617'),
      'hwo_agg':('sporeshwo/table3.csv','HD OName1 Teff Inst nRV nSAI Ref',lambda x:x['HD']=='115617'),
      'cls':('../rv_coord/reports/prongF_cls_ep1_peaks.csv','CPS P_cand K_ms msini_me n_ep1 known_flag alias_flag',lambda x:x['CPS']=='gl625'),
      'yr':('yields/results/peaks.csv','star noise rank P M K Q',lambda x:x['star']=='GJ 625'),
      'nearby':('../rv_neon/reports/carmenes_hz_candidates_all.csv','star carmenes_id p_rot P_cand prot_flag p_hz_in_opt min_act_col min_act_p alias_flag',lambda x:x['star']in ('HD 216899','HD 285968','V1352 Ori',"Luyten\'s Star",'Ross 85','Lalande 21185')),
      'g':('../rv_coord/reports/prongG_harps_ep1_peaks.csv','main_id mass P_cand msini_me min_ccf_col min_ccf_p alias_flag',lambda x:x['main_id'].replace(' ','')in ('Ross85','Ross47','HD216899','HD285968')),
      'kpf':('kpf/counts.csv','targname n mean_ra mean_de',lambda x:True),
      'mast_local':(H/'results/ps_compact.csv','hostname tic gaia_dr3_id',lambda x:x['hostname']in ('Proxima Cen','GJ 367')),
      'sky_mag':('../rv_neid/catalog/neidl2_all_clusters.csv','cluster_id best_name ra_deg dec_deg n_nights_clean n_hr_nights hr_span_d',lambda x:x['cluster_id']=='607'),
    }
    for tag,(src,cols,test)in requests.items():
        rows=[x for x in project(Path(src),cols)if test(x)]
        if not rows:raise ValueError(tag)
        write(p/(tag+'.csv'),rows);print(tag,len(rows))
    if read(p/'mast_local.csv')!=read(DST/'priors.csv'):raise ValueError('TIC provenance')
    jwrite(p/'ledger.json',log)
if __name__=='__main__':supporting()
