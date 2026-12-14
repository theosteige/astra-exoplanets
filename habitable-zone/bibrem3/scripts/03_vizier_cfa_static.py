#!/usr/bin/env python3
"""
Step 3: Query VizieR CfA mirror (vizier.cfa.harvard.edu) with STRICTLY
allowlisted static metadata columns ONLY.

Programmatic safety guards:
- Endpoint locked to https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
- Explicit per-table column allowlist verified against a forbidden-column regex
  (blocks T0/t0/Epoch/BJD/MJD/Date/Q/TTV/RV/RVS/Obs/Img/Nobs/Quarter/Time0/Time1)
- Pace <= 1 req/s (1.15s minimum interval)
- Tracks total bytes transferred
- Portable relative paths only
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

RAW_DIR = os.path.join("bibrem3", "raw")
VIZIER_CFA = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
HEADERS = {"User-Agent": "static-audit-bibrem3/1.0 (allowlisted static metadata only)"}

FORBIDDEN_COL_RE = re.compile(
    r"^(t0|T0|e_t0|e_T0|E_t0|dt0|Epoch|e_Epoch|Ep|EpK|BJD|BJD0|e_BJD0|MJD|Date|"
    r"Q|Nobs|Obs|Img|TTV.*|tn|Transit|Time0|Time1|"
    r"RV|e_RV|n_RV|o_RV.*|RVS.*|RVamp|RVgof|RVchi2|RVTdur|RVtemp.*|RVNper|dr2RV.*|"
    r"EpochPh|EpochRV|XPsamp|XPcont|Tint|Nf|injEpoch|refEpoch.*)$",
    re.IGNORECASE,
)

TARGETS = [
    {
        "label": "KIC_9114614",
        "kic": 9114614,
        "koi_num": 5616,
        "koi_prefix": "K05616",
        "tic": 268931174,
        "gaia_dr3": "2085190786673131008",
        "ra": 299.56709527261,
        "dec": 45.47353017068,
        "p_exp": 117.68022408,
    },
    {
        "label": "KIC_8282651",
        "kic": 8282651,
        "koi_num": 2193,
        "koi_prefix": "K02193",
        "tic": 164671623,
        "gaia_dr3": "2106617691313437568",
        "ra": 284.1077687503499,
        "dec": 44.24583126534001,
        "p_exp": 104.53904250,
    },
    {
        "label": "KIC_6036286",
        "kic": 6036286,
        "koi_num": 5228,
        "koi_prefix": "K05228",
        "tic": 394173057,
        "gaia_dr3": "2101470843027211904",
        "ra": 289.8157218829,
        "dec": 41.396423715119994,
        "p_exp": 72.1786,
    },
]

# Strictly allowlisted static queries (table -> query_mode, allowlisted columns)
# Modes:
#   "kic": filter by KIC=<kic> (query all 3 KICs in one request via KIC=a,b,c or individual!)
#   "gaia": filter by Source=<gaia_dr3>
#   "tic": filter by TIC=<tic>
#   "koi_num": filter by KOI=<koi_num> (or range koi_num..koi_num+0.99)
#   "cone": positional cone around each target (with radius_arcsec)

BATCH_KEY_QUERIES = [
    # 1. Gaia DR3 exact targets
    {
        "name": "gaia_dr3_targets",
        "table": "I/355/gaiadr3",
        "filter_col": "Source",
        "filter_vals": [t["gaia_dr3"] for t in TARGETS],
        "cols": ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "RPlx", "PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
                 "epsi", "sepsi", "IPDgofha", "IPDfmp", "IPDfow", "RUWE", "Dup", "Gmag", "e_Gmag", "BP-RP",
                 "E(BP/RP)", "VarFlag", "NSS", "Teff", "logg", "[Fe/H]", "Dist", "AG"],
    },
    # 2. Gaia DR3 variability classifier
    {
        "name": "gaia_dr3_varclass",
        "table": "I/358/vclassre",
        "filter_col": "Source",
        "filter_vals": [t["gaia_dr3"] for t in TARGETS],
        "cols": ["Source", "Classifier", "Class", "ClassSc"],
    },
    # 3. TIC v8.2 static catalog
    {
        "name": "tic82_targets",
        "table": "IV/39/tic82",
        "filter_col": "TIC",
        "filter_vals": [str(t["tic"]) for t in TARGETS],
        "cols": ["TIC", "GAIA", "KIC", "S/G", "Plx", "e_Plx", "Gmag", "Tmag", "Teff", "logg",
                 "Rad", "Mass", "rho", "LClass", "Dist", "Rcont", "Disp", "m_TIC"],
    },
    # 4. El-Badry+ 2021 wide binaries (check Source1 and Source2)
    {
        "name": "elbadry21_s1",
        "table": "J/MNRAS/506/2269/catalog",
        "filter_col": "Source1",
        "filter_vals": [t["gaia_dr3"] for t in TARGETS],
        "cols": ["Source1", "Source2", "Plx1", "Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2",
                 "RUWE1", "RUWE2", "Gmag1", "Gmag2", "BP-RP1", "BP-RP2", "theta", "sepAU", "BinType", "R"],
    },
    {
        "name": "elbadry21_s2",
        "table": "J/MNRAS/506/2269/catalog",
        "filter_col": "Source2",
        "filter_vals": [t["gaia_dr3"] for t in TARGETS],
        "cols": ["Source1", "Source2", "Plx1", "Plx2", "pmRA1", "pmRA2", "pmDE1", "pmDE2",
                 "RUWE1", "RUWE2", "Gmag1", "Gmag2", "BP-RP1", "BP-RP2", "theta", "sepAU", "BinType", "R"],
    },
    # 5. Kepler EB Catalog (Kirk+ 2016) exact KIC check (NO BJD0!)
    {
        "name": "kirk16_eb_kic",
        "table": "J/AJ/151/68/catalog",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff", "HB", "DV"],
    },
    # 6. DR25 Thompson+ 2018 (NO table6 TTVs, NO Nttv!)
    {
        "name": "thompson18_dr25_kic",
        "table": "J/ApJS/235/38/kic",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "PapVII", "M17", "HZ", "FP"],
    },
    {
        "name": "thompson18_dr25_ephemmatch",
        "table": "J/ApJS/235/38/table8",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Pl", "Parent", "Prat", "Sep", "DRow", "DCol", "Kpmag", "Dmag", "Drat", "Mech", "Flag"],
    },
    {
        "name": "thompson18_dr25_hz",
        "table": "J/ApJS/235/38/table7",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "f_KOI", "KIC", "Kepler", "Per", "Rp", "Sp", "Tstar", "Rstar", "MES", "Score"],
    },
    # 7. DR24 Coughlin+ 2016 (NO Epoch!)
    {
        "name": "coughlin16_dr24_tce",
        "table": "J/ApJS/224/12/tce",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "FP", "P", "Period", "Dur", "MES", "LPP-DV", "S-oe-dv", "S-sec-dv", "S-pos-dv"],
    },
    {
        "name": "coughlin16_dr24_ephemmatch",
        "table": "J/ApJS/224/12/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "P", "Parent", "Prat", "Dist", "dRow", "dCol", "Kpmag", "dmag", "Drat", "Cont", "Flag"],
    },
    # 8. Mullally+ 2015 Q1-Q16 KOIs (NO Epoch!)
    {
        "name": "mullally15_kois",
        "table": "J/ApJS/217/31/KOIs",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["n_KOI", "KOI", "KIC", "TCE", "FP", "V-Shape", "Flag", "Per", "e_Per", "Depth", "e_Depth", "Rad", "E_Rad", "e_Rad"],
    },
    # 9. Rowe+ 2015 Q1-Q12 KOIs (NO table2 TTVs, NO T0!)
    {
        "name": "rowe15_table1",
        "table": "J/ApJS/217/16/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "Np", "Nt", "Teff", "log(g)", "[Fe/H]", "R*", "pP"],
    },
    {
        "name": "rowe15_table4",
        "table": "J/ApJS/217/16/table4",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "P", "f_P", "e_P", "Rp", "E_Rp", "e_Rp", "b", "Rp/R*", "Depth", "Tdur", "S/N"],
    },
    # 10. Burke+ 2014 Q1-Q8 KOIs (NO Epoch!)
    {
        "name": "burke14_kois",
        "table": "J/ApJS/210/19/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Per", "Depth", "b", "Dur", "Rp/R*", "SNR", "Rp", "Teq", "St", "New"],
    },
    # 11. Batalha+ 2013 Q1-Q6 KOIs (NO t0!)
    {
        "name": "batalha13_table9",
        "table": "J/ApJS/204/24/table9",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "T", "KIC", "Kpmag", "Per", "e_Per", "Rp", "a", "Teq", "Dur", "Depth", "r/R*", "b", "SNR"],
    },
    # 12. Morton+ 2016 FPP & validation (NO TTV?!)
    {
        "name": "morton16_table5",
        "table": "J/ApJ/822/86/table5",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "Np", "M*", "R*", "Teff", "logg", "[Fe/H]", "Dist"],
    },
    {
        "name": "morton16_table6_fpp",
        "table": "J/ApJ/822/86/table6",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "HZ", "Per", "Rp", "SNR", "dsec", "rexcl", "PrEB", "PrEB2", "PrHEB", "PrHEB2",
                 "PrBEB", "PrBEB2", "Prboxy", "Prlong", "fp", "pos", "sos", "Disp", "FPP", "e_FPP", "Fail", "Kepler"],
    },
    # 13. Berger+ 2018 & Berger+ 2020 Gaia-Kepler stellar & planet properties
    {
        "name": "berger18_stars",
        "table": "J/ApJ/866/99/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["Np", "KIC", "Gaia", "Teff", "Dist", "R*", "E_R*", "e_R*", "Evol", "Bin"],
    },
    {
        "name": "berger18_planets",
        "table": "J/ApJ/866/99/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "Rp", "E_Rp", "e_Rp", "Fp", "Bin"],
    },
    {
        "name": "berger20_stars_in",
        "table": "J/AJ/159/280/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "plx", "e_plx", "[Fe/H]", "RUWE", "Ncomp", "KsCorr", "State"],
    },
    {
        "name": "berger20_stars_out",
        "table": "J/AJ/159/280/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Mass", "E_Mass", "e_Mass", "Teff", "logg", "[Fe/H]", "Rad", "E_Rad", "e_Rad", "rho", "Lum", "Age", "f_Age", "Dist"],
    },
    {
        "name": "berger20_planets",
        "table": "J/AJ/160/108/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "KOIs", "PD", "Radius", "E_Radius", "e_Radius", "a", "Flux", "Flag"],
    },
    # 14. Swift+ 2015 Cool KOIs VIII (NO t0!)
    {
        "name": "swift15_stars",
        "table": "J/ApJS/218/26/table5",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Npl", "M*", "R*", "Teff", "[Fe/H]", "Prot", "Kpmag"],
    },
    {
        "name": "swift15_lc_fits",
        "table": "J/ApJS/218/26/table1",
        "filter_col": "KOI",
        "filter_vals": ["5228*", "2193*", "5616*"],
        "cols": ["KOI", "f_KOI", "Per", "dPer", "Rp/R*", "dRp/R*", "Ttot", "b"],
    },
    {
        "name": "swift15_fpp",
        "table": "J/ApJS/218/26/table4",
        "filter_col": "KOI",
        "filter_vals": ["5228*", "2193*", "5616*"],
        "cols": ["KOI", "f_KOI", "FPP", "f_FPP", "P", "fps", "fpv"],
    },
    # 15. Armstrong+ 2017 SOM transit shapes, Hamer+ 2024 MMR, Lu+ 2024 single/multi
    {
        "name": "armstrong17_som",
        "table": "J/MNRAS/465/2634/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "theta1", "theta2"],
    },
    {
        "name": "hamer24_mmr",
        "table": "J/AJ/167/55/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI-in", "KOI-out", "Adjacent", "2:1Dist", "3:2Dist", "4:3Dist", "3:1Dist", "Res1O", "Res2O"],
    },
    {
        "name": "lu24_planets",
        "table": "J/AJ/168/92/table4",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Type", "Rp", "e_Rp", "Per"],
    },
    # 16. Coughlin+ 2014 Ephemeris Matching (CRITICAL! NO BJD!)
    {
        "name": "coughlin14_table1",
        "table": "J/AJ/147/119/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["Type", "KOI", "FP", "KEB", "GEB", "KIC", "Per", "Depth", "Kpmag"],
    },
    {
        "name": "coughlin14_table2_fp",
        "table": "J/AJ/147/119/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "oX", "oY", "Kpmag", "dmag", "D2/D1", "F"],
    },
    {
        "name": "coughlin14_table2_as_parent",
        "table": "J/AJ/147/119/table2",
        "filter_col": "PKIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["Cont", "KOI", "KIC", "PName", "PKIC", "P", "P1:P2", "Dist", "oX", "oY", "Kpmag", "dmag", "D2/D1", "F"],
    },
    # 17. Independent planet searches / single transits (NO Epoch/Ep/t0/Q!)
    {
        "name": "huang13_table2",
        "table": "J/MNRAS/429/2001/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "PerK", "Per", "l_Dip", "Dip", "SNR", "DSP", "Com"],
    },
    {
        "name": "huang13_table3_fp",
        "table": "J/MNRAS/429/2001/table3",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "PerK", "Per", "Xdisp", "Ydisp", "SNR"],
    },
    {
        "name": "huang13_table5_cand",
        "table": "J/MNRAS/429/2001/table5",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Per", "e_Per", "Rp", "e_Rp", "Rp/R*", "b", "SNR", "DSP", "Com"],
    },
    {
        "name": "ofir13_fits",
        "table": "J/A+A/555/A58/fits",
        "filter_col": "KOI",
        "filter_vals": ["2193*", "5616*", "5228*"],
        "cols": ["KOI", "New", "Per", "e_Per", "Depth", "r/R*", "d/R*", "incl", "Rp", "a", "Teq"],
    },
    {
        "name": "kawahara19_single_clean",
        "table": "J/AJ/157/218/table3",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "Kepler", "Rp", "P", "E_P", "e_P", "b"],
    },
    {
        "name": "kunimoto20_cands",
        "table": "J/AJ/159/124/table5",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "P", "R", "a", "Teq", "S/N", "FPP", "Status", "Note"],
    },
    # 18. Rotation / Starlight Modulations / Activity (STRICTLY NO Q / quarters!)
    {
        "name": "mcquillan14_rot",
        "table": "J/ApJS/211/24/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "Rper", "LPH", "w"],
    },
    {
        "name": "mcquillan14_norot",
        "table": "J/ApJS/211/24/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Teff", "log(g)", "Mass", "Prot", "e_Prot", "LPH", "w"],
    },
    {
        "name": "santos19_rot_mk",
        "table": "J/ApJS/244/21/table3",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"],
    },
    {
        "name": "santos19_norot_mk",
        "table": "J/ApJS/244/21/table4",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Kpmag", "Teff", "logg", "Mass", "Fl1", "DMK", "Fl2", "Fl3", "Fl4", "Fl5"],
    },
    {
        "name": "santos21_rot_gf",
        "table": "J/ApJS/255/17/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Kpmag", "Teff", "logg", "Mass", "Prot", "E_Prot", "Sph", "E_Sph", "flag1", "flag2", "flag3", "flag4", "flag5"],
    },
    {
        "name": "mazeh15_koi_rot",
        "table": "J/ApJ/801/3/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Teff", "log(g)", "Prot", "e_Prot", "Rvar", "LPH", "w", "D", "N", "C", "G", "T", "F", "R"],
    },
    {
        "name": "mcquillan13_koi_rot",
        "table": "J/ApJ/775/L11/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Teff", "Rp", "Porb", "Prot", "e_Prot", "Rvar", "Flag"],
    },
    {
        "name": "reinhold13_rot",
        "table": "J/A+A/560/A4/table",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "P1", "e_P1", "P2", "e_P2", "Teff", "logg", "Rvar"],
    },
    {
        "name": "walkowicz13_koi_var",
        "table": "J/MNRAS/436/1883/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "KOI", "Teff", "logg", "logVar", "Per", "e_Per", "Ro", "Age"],
    },
    {
        "name": "mathur23_activity",
        "table": "J/ApJ/952/131/table1",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KIC", "Teff", "logg", "Mstar", "Rstar", "Age", "RUWE", "flSp", "flKOI", "flBin", "flag"],
    },
    # 19. High-res imaging static multiplicity summaries & companion tables (NO Date/MJD/Nobs/Img/Q!)
    {
        "name": "furlan17_summary",
        "table": "J/AJ/153/71/table2",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Nc", "corr", "Ncp", "Npc", "Nfp", "Rp", "Kpmag", "Tel"],
    },
    {
        "name": "furlan17_limits",
        "table": "J/AJ/153/71/table3",
        "filter_col": "KIC",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "KIC", "Nc", "corr", "Tel", "Inst", "Flt", "PSF", "Dmag", "Sep"],
    },
    {
        "name": "furlan17_companions_t8",
        "table": "J/AJ/153/71/table8",
        "filter_col": "KIC1",
        "filter_vals": [str(t["kic"]) for t in TARGETS],
        "cols": ["KOI", "m_KOI", "corr", "KIC1", "KIC2", "Sep", "e_Sep", "PA", "e_PA", "Dimag", "DLP600"],
    },
    {
        "name": "ziegler17_t4_secure_in",
        "table": "J/AJ/153/66/table4",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"],
    },
    {
        "name": "ziegler17_t5_secure_out",
        "table": "J/AJ/153/66/table5",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"],
    },
    {
        "name": "ziegler17_t6_likely_in",
        "table": "J/AJ/153/66/table6",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"],
    },
    {
        "name": "ziegler17_t7_likely_out",
        "table": "J/AJ/153/66/table7",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "Filter", "Signi", "Sep", "e_Sep", "PA", "Dmag", "e_Dmag", "SpType", "DetHigh", "DetLow", "NKOI"],
    },
    {
        "name": "ziegler17_t9_list",
        "table": "J/AJ/153/66/table9",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "imag", "Filter", "SpType", "Det"],
    },
    {
        "name": "ziegler18_t9_list",
        "table": "J/AJ/155/161/table9",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*"],
        "cols": ["KOI", "Np", "Kpmag", "Qual", "Comp"],
    },
    {
        "name": "kraus16_t1",
        "table": "J/AJ/152/8/table1",
        "filter_col": "KOI",
        "filter_vals": ["K05616*", "K02193*", "K05228*", "5616*", "2193*", "5228*"],
        "cols": ["Type", "KOI", "I/PSF", "Iml", "NRMl", "NRMc", "Kpmag", "Ksmag", "Kepler"],
    },
]

CONE_QUERIES = [
    # Gaia DR3 neighborhood within 20" (crowding / faint blends / comoving companions)
    {
        "name": "gaia_dr3_nearby_20arcsec",
        "table": "I/355/gaiadr3",
        "radius_arcsec": 20,
        "cols": ["_r", "Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "pmRA", "pmDE", "RUWE", "IPDfmp", "Gmag", "BP-RP", "VarFlag", "NSS"],
    },
    # Kepler Eclipsing Binary Catalog within 60" (field EB contamination check! NO BJD0!)
    {
        "name": "kirk16_eb_nearby_60arcsec",
        "table": "J/AJ/151/68/catalog",
        "radius_arcsec": 60,
        "cols": ["_r", "KIC", "Per", "e_Per", "Morph", "Kpmag", "Teff"],
    },
    # AAVSO VSX within 60" (field variable/EB check! NO Epoch!)
    {
        "name": "vsx_nearby_60arcsec",
        "table": "B/vsx/vsx",
        "radius_arcsec": 60,
        "cols": ["_r", "Name", "Type", "max", "min", "Period"],
    },
]

total_bytes = 0
last_req = 0.0


def assert_allowlist_safe(cols: list[str], context: str):
    for c in cols:
        if FORBIDDEN_COL_RE.match(c):
            raise RuntimeError(f"POLICY VIOLATION BLOCKED in {context}: forbidden column '{c}'")


def fetch_vizier(params: dict) -> tuple[str, int]:
    global total_bytes, last_req
    now = time.time()
    wait = 1.15 - (now - last_req)
    if wait > 0:
        time.sleep(wait)
    url = VIZIER_CFA + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers=HEADERS)
    last_req = time.time()
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
        total_bytes += len(raw)
        return raw.decode("utf-8", errors="replace"), len(raw)


def parse_tsv_rows(tsv_text: str, allow_cols: list[str]) -> list[dict]:
    rows = []
    cols = None
    seen_dashes = False
    for line in tsv_text.splitlines():
        if line.startswith("#") or not line.strip():
            if not line.strip():
                cols = None
                seen_dashes = False
            continue
        parts = [p.strip() for p in line.split("\t")]
        if cols is None:
            cols = parts
            # Double-check returned header against forbidden regex!
            for c in cols:
                if FORBIDDEN_COL_RE.match(c):
                    raise RuntimeError(f"POLICY VIOLATION in returned header: '{c}'")
            seen_dashes = False
        elif not seen_dashes:
            if all(set(p) <= set("-") and len(p) >= 2 for p in parts if p):
                seen_dashes = True
        else:
            row = {k: v for k, v in zip(cols, parts) if v != ""}
            if row:
                rows.append(row)
    return rows


def main():
    # Pre-validate ALL column allowlists before a single HTTP request!
    for q in BATCH_KEY_QUERIES:
        assert_allowlist_safe(q["cols"], q["name"])
    for q in CONE_QUERIES:
        assert_allowlist_safe(q["cols"], q["name"])

    receipt = {
        "endpoint": VIZIER_CFA,
        "policy": "VizieR CfA mirror, programmatically enforced static allowlists only (zero timing/T0/epoch/quarter/TTV/RV/spectra/images)",
        "key_queries": {},
        "cone_queries": {},
        "total_bytes": 0,
    }

    # 1. Batch key queries (1 request per table for all 3 targets!)
    for q in BATCH_KEY_QUERIES:
        name = q["name"]
        params = {
            "-source": q["table"],
            "-out": ",".join(q["cols"]),
            "-out.max": "50",
            q["filter_col"]: ",".join(q["filter_vals"]),
        }
        try:
            txt, nb = fetch_vizier(params)
            rows = parse_tsv_rows(txt, q["cols"])
            receipt["key_queries"][name] = {
                "table": q["table"],
                "filter": {q["filter_col"]: q["filter_vals"]},
                "allowlisted_cols": q["cols"],
                "bytes": nb,
                "row_count": len(rows),
                "rows": rows,
            }
            if rows:
                print(f"[HIT {len(rows):2d}] {name:28s} ({q['table']})")
            else:
                print(f"[  0   ] {name:28s} ({q['table']})")
        except Exception as e:
            receipt["key_queries"][name] = {"table": q["table"], "error": str(e)}
            print(f"[ERR   ] {name:28s}: {e}")

    # 2. Cone queries per target
    for t in TARGETS:
        label = t["label"]
        coord = f"{t['ra']:.7f} {t['dec']:+.7f}"
        receipt["cone_queries"][label] = {}
        for q in CONE_QUERIES:
            name = q["name"]
            params = {
                "-source": q["table"],
                "-c": coord,
                "-c.rs": str(q["radius_arcsec"]),
                "-out": ",".join(q["cols"]),
                "-out.max": "50",
                "-sort": "_r",
            }
            try:
                txt, nb = fetch_vizier(params)
                rows = parse_tsv_rows(txt, q["cols"])
                receipt["cone_queries"][label][name] = {
                    "table": q["table"],
                    "coord": coord,
                    "radius_arcsec": q["radius_arcsec"],
                    "allowlisted_cols": q["cols"],
                    "bytes": nb,
                    "row_count": len(rows),
                    "rows": rows,
                }
                print(f"[CONE {len(rows):2d}] {label} {name}")
            except Exception as e:
                receipt["cone_queries"][label][name] = {"table": q["table"], "error": str(e)}
                print(f"[ERR    ] {label} {name}: {e}")

    receipt["total_bytes"] = total_bytes
    out_path = os.path.join(RAW_DIR, "vizier_cfa_static_receipt.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote {out_path} ({total_bytes} bytes total)")


if __name__ == "__main__":
    main()
