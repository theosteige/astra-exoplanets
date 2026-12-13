from gaia import *
COLS='source_id,solution_type,original_solution_types,subtype,bit_index,obj_func_value,gof,significance,efficiency,bic,flags,astrometric_n_obs_al,astrometric_n_good_obs_al,ra,dec,parallax,parallax_error,pmra,pmdec,period,period_error,t_periastron,t_periastron_error,eccentricity,eccentricity_error,inclination,inclination_error,arg_periastron,arg_periastron_error,pos_ascending_node,semi_major_axis,semi_major_axis_error,a_thiele_innes,a_thiele_innes_error,b_thiele_innes,b_thiele_innes_error,f_thiele_innes,f_thiele_innes_error,g_thiele_innes,g_thiele_innes_error,astrometric_jitter,tuwe,rv_used,rv_n_obs_primary,center_of_mass_velocity,center_of_mass_velocity_error,semi_amplitude_primary,semi_amplitude_primary_error,semi_amplitude_secondary,largest_gap_in_phase'
def perform(arg):
    tag,q=arg
    x=query(q,tag,top=360000)
    print(tag,len(x),flush=True)
    if len(x)<30:print(x.iloc[:6,:4].to_string(index=False),flush=True)
def queries():
    sql=[('allplanets','SELECT * FROM gaiadr4.gaia_exoplanet_candidates'),
         ('alltransits','SELECT * FROM gaiadr4.vari_planetary_transit'),
         ('orbitfields','SELECT solution_type, count(*) AS nobs, count(a_thiele_innes) AS ati, count(semi_major_axis) AS sma FROM gaiadr4.nss_two_body_orbit GROUP BY solution_type')]
    # Conservative bound on photocentre displacement vs distance and period.
    for suffix in ['_supp','']:
        keep='parallax>3.5 AND period BETWEEN 35 AND 6000 AND parallax>12*parallax_error AND period>3*period_error AND ((abs(a_thiele_innes)<parallax*0.110 AND abs(b_thiele_innes)<parallax*0.110 AND abs(f_thiele_innes)<parallax*0.110 AND abs(g_thiele_innes)<parallax*0.110) OR semi_major_axis<parallax*0.110)'
        sql.append(('orbits'+suffix,f'SELECT {COLS} FROM gaiadr4.nss_two_body_orbit{suffix} WHERE {keep}'))
    return sql
if __name__=='__main__':
    tasks=queries()
    print(parallel(perform,tasks,1))
