#!/usr/bin/env python3
"""
Step 4: Metadata-only alias, harmonic, crowding, neighbor-variable/EB, and
astrometric/photometric multiplicity trap analysis for all 8 targets.
Also scrubs any residual Phase* columns in data/02b_vizier_120as.json and runs
light supplemental static catalog checks (IJspeert+2021 TESS EBs, Shan+2024 rotation, GCNS).
Strictly non-time-resolved static metadata only; no observations, epochs, or windows.
"""

import json
import math
import time
import requests

HEADERS = {"User-Agent": "bibfr8-static-audit/1.0 (personal astronomical scratch metadata audit)"}
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SESSION = requests.Session()
SESSION.headers.update(HEADERS)

# TESS / lunar static reference periods (days) — purely astronomical/spacecraft constants, no target windows
REF_PERIODS = [
    ("TESS_orbit_13.70d", 13.70),
    ("TESS_sector_27.40d", 27.40),
    ("Lunar_sidereal_27.32d", 27.32166),
    ("Lunar_synodic_29.53d", 29.53059),
]

# Approximate empirical M-dwarf Gaia DR3 main sequence (BP-RP -> M_G, Pecaut & Mamajek / Gaia EDR3 locus)
MS_LOCUS = [
    (1.80, 8.20),
    (2.00, 8.85),
    (2.10, 9.15),
    (2.20, 9.45),
    (2.35, 9.90),
    (2.50, 10.35),
    (2.75, 11.05),
    (2.80, 11.20),
    (3.00, 11.75),
    (3.20, 12.25),
    (3.40, 12.75),
]


def interp_ms_mg(bprp):
    if bprp is None:
        return None
    if bprp <= MS_LOCUS[0][0]:
        return MS_LOCUS[0][1]
    if bprp >= MS_LOCUS[-1][0]:
        return MS_LOCUS[-1][1]
    for (x0, y0), (x1, y1) in zip(MS_LOCUS[:-1], MS_LOCUS[1:]):
        if x0 <= bprp <= x1:
            t = (bprp - x0) / (x1 - x0)
            return y0 + t * (y1 - y0)
    return None


def ffloat(v):
    try:
        return float(v)
    except Exception:
        return None


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_a = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_a = max(-1.0, min(1.0, cos_a))
    return math.degrees(math.acos(cos_a)) * 3600.0


def check_ratio_matches(p_prov, p_ref, label, max_num=6, max_den=4, tol_frac=0.025):
    """Flag close low-integer rational ratios P_prov / P_ref ~= num / den."""
    hits = []
    seen = set()
    for num in range(1, max_num + 1):
        for den in range(1, max_den + 1):
            if math.gcd(num, den) != 1:
                continue
            target_ratio = num / den
            actual_ratio = p_prov / p_ref
            rel_err = abs(actual_ratio - target_ratio) / target_ratio
            if rel_err <= tol_frac:
                key = (num, den)
                if key not in seen:
                    seen.add(key)
                    hits.append({
                        "ref": label,
                        "p_ref_d": round(p_ref, 6),
                        "ratio_expr": f"{num}/{den}" if den > 1 else f"{num}x",
                        "actual_ratio": round(actual_ratio, 5),
                        "rel_err_pct": round(rel_err * 100.0, 4),
                    })
    hits.sort(key=lambda x: x["rel_err_pct"])
    return hits


def scrub_phase_from_02b():
    with open("data/02b_vizier_120as.json", "r", encoding="utf-8") as f:
        d = json.load(f)
    scrubbed = 0
    for t in d["targets"]:
        for grp in ("hits_120as", "hits_primary_15as"):
            for tbl in t.get(grp, []):
                for row in tbl.get("rows", []):
                    drop = [k for k in list(row.keys()) if k != "_redacted_cols" and "phase" in k.lower()]
                    if drop:
                        red = set(row.get("_redacted_cols", []))
                        for k in drop:
                            row.pop(k, None)
                            red.add(k)
                            scrubbed += 1
                        row["_redacted_cols"] = sorted(red)
    with open("data/02b_vizier_120as.json", "w", encoding="utf-8") as f:
        json.dump(d, f, indent=2)
    return d, scrubbed


def parse_asu(text):
    results = []
    lines = text.splitlines()
    cur_table, cur_title = None, None
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#Name:"):
            cur_table = line.split(":", 1)[1].strip()
            i += 1
            continue
        if line.startswith("#Title:"):
            cur_title = line.split(":", 1)[1].strip()
            i += 1
            continue
        if not line or line.startswith("#"):
            i += 1
            continue
        if i + 2 < len(lines) and lines[i + 2].strip() and set(lines[i + 2].replace("\t", "").strip()) <= {"-"}:
            headers = [h.strip() for h in line.split("\t")]
            i += 3
            rows = []
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                vals = [v.strip() for v in lines[i].split("\t")]
                safe = {}
                for k, v in zip(headers, vals):
                    if v and not any(b in k.lower() for b in ("bjd", "hjd", "mjd", "epoch", "time", "date", "sector", "rv", "vrad", "vel", "phase", "dur")):
                        safe[k] = v
                rows.append(safe)
                i += 1
            if rows:
                results.append({"table": cur_table, "title": cur_title, "rows": rows})
        else:
            i += 1
    return results


def main():
    with open("data/01_cds_resolve.json", "r", encoding="utf-8") as f:
        s1 = json.load(f)
    s2b, n_scrub = scrub_phase_from_02b()
    with open("data/03d_lu2024_prot.json", "r", encoding="utf-8") as f:
        lu24 = json.load(f)

    s2b_by_tic = {t["tic"]: t for t in s2b["targets"]}
    lu24_by_tic = {h["_matched_tic"]: h for h in lu24.get("hits", [])}

    # Light supplemental VizieR check: IJspeert+2021 TESS EBs (J/A+A/652/A120), Shan+2024 M-dwarf rot (J/A+A/684/A9), GCNS (J/A+A/649/A6)
    supp_cats = ["J/A+A/652/A120", "J/A+A/684/A9", "J/A+A/649/A6/table1c"]
    supp_errors = []

    # Also retry the 1 Zenodo exact 2MASS query that timed out in 03c ("15055374-5228386")
    zenodo_last_retry = None
    try:
        time.sleep(0.8)
        rz = SESSION.get("https://zenodo.org/api/records", params={"q": '"15055374-5228386"', "size": 3}, timeout=45)
        rz.raise_for_status()
        zenodo_last_retry = {"query": '"15055374-5228386"', "total": rz.json().get("hits", {}).get("total", 0)}
    except Exception as e:
        zenodo_last_retry = {"query": '"15055374-5228386"', "error": str(e)[:120]}

    out = {
        "scrubbed_phase_fields_02b": n_scrub,
        "zenodo_last_retry": zenodo_last_retry,
        "targets": [],
        "errors": supp_errors,
    }

    for t in s1["targets"]:
        tic = t["tic"]
        p_prov = t["p_prov"]
        gp = t.get("gaiadr3_primary") or {}
        tp = t.get("tic82_primary") or {}

        ra_g = ffloat(tp.get("RAJ2000")) or t.get("ra_2mass_deg")
        dec_g = ffloat(tp.get("DEJ2000")) or t.get("dec_2mass_deg")
        g_mag = ffloat(gp.get("Gmag"))
        t_mag = ffloat(tp.get("Tmag"))
        plx = ffloat(gp.get("Plx"))
        bprp = ffloat(gp.get("BP-RP"))
        ruwe = ffloat(gp.get("RUWE"))
        epsi = ffloat(gp.get("epsi"))
        sepsi = ffloat(gp.get("sepsi"))
        ipdfmp = ffloat(gp.get("IPDfmp"))
        ipdgofha = ffloat(gp.get("IPDgofha"))

        # 1. CMD / Photometric binary excess (Delta M_G relative to empirical single-star M-dwarf locus)
        mg_abs = (g_mag + 5.0 * math.log10(plx / 1000.0) + 5.0) if (g_mag is not None and plx and plx > 0) else None
        mg_ms = interp_ms_mg(bprp)
        # Positive delta_mg_bright = brighter than single-star locus (equal-mass binary is ~0.75 mag brighter!)
        delta_mg_bright = round(mg_ms - mg_abs, 3) if (mg_abs is not None and mg_ms is not None) else None

        # 2. Close TIC v8.2 neighbors (TESS-band Tmag dilution within 21" = 1 TESS px & 60" = ~3 TESS px)
        tic_close_21 = []
        tic_close_60 = []
        tic_fr_21 = 0.0
        tic_fr_60 = 0.0
        for tn in t.get("tic82_neighbors_60as", []):
            if str(tn.get("TIC", "")).strip() == tic:
                continue
            r2, d2 = ffloat(tn.get("RAJ2000")), ffloat(tn.get("DEJ2000"))
            tm2 = ffloat(tn.get("Tmag"))
            sep = angsep_arcsec(ra_g, dec_g, r2, d2) if (r2 is not None and d2 is not None and ra_g is not None and dec_g is not None) else ffloat(tn.get("_r"))
            if sep is None:
                continue
            dt = (tm2 - t_mag) if (tm2 is not None and t_mag is not None) else None
            fr = (10.0 ** (-0.4 * dt)) if dt is not None else None
            entry = {
                "TIC": tn.get("TIC"),
                "GAIA": tn.get("GAIA"),
                "sep_J2000_arcsec": round(sep, 2),
                "Tmag": tm2,
                "dT": round(dt, 2) if dt is not None else None,
                "flux_ratio_T": round(fr, 5) if fr is not None else None,
                "max_eb50_ppm_if_in_ap": round(5e5 * fr / (1.0 + fr), 1) if fr is not None else None,
            }
            if sep <= 21.0:
                tic_close_21.append(entry)
                if fr is not None:
                    tic_fr_21 += fr
            if sep <= 60.0:
                if dt is None or dt <= 5.0:
                    tic_close_60.append(entry)
                if fr is not None:
                    tic_fr_60 += fr
        tic_close_21.sort(key=lambda x: x["sep_J2000_arcsec"])
        tic_close_60.sort(key=lambda x: x["sep_J2000_arcsec"])

        # 2b. Close Gaia DR3 neighbors (using _r from J2000 center; catches faint/flagged sources missing from TIC)
        gaia_close_21 = []
        gaia_close_60 = []
        total_flux_ratio_21 = 0.0
        total_flux_ratio_60 = 0.0
        for g in t.get("gaiadr3_cone_60as", []):
            if str(g.get("Source", "")).strip() == t["gaia_resolved"]:
                continue
            sep = ffloat(g.get("_r"))
            gm2 = ffloat(g.get("Gmag"))
            if sep is None:
                continue
            dg = (gm2 - g_mag) if (gm2 is not None and g_mag is not None) else None
            fr = (10.0 ** (-0.4 * dg)) if dg is not None else None
            entry = {
                "Source": g.get("Source"),
                "r_from_2mass_arcsec": round(sep, 2),
                "Gmag": gm2,
                "dG": round(dg, 2) if dg is not None else None,
                "flux_ratio_G": round(fr, 5) if fr is not None else None,
                "max_eb50_ppm_if_100pct_in_ap": round(5e5 * fr / (1.0 + fr), 1) if fr is not None else None,
                "RUWE": g.get("RUWE"),
                "IPDfmp": g.get("IPDfmp"),
                "NSS": g.get("NSS"),
                "VarFlag": g.get("VarFlag"),
            }
            if sep <= 21.0:
                gaia_close_21.append(entry)
                if fr is not None:
                    total_flux_ratio_21 += fr
            if sep <= 60.0 and (dg is None or dg <= 5.0):
                gaia_close_60.append(entry)
            if sep <= 60.0 and fr is not None:
                total_flux_ratio_60 += fr
        gaia_close_21.sort(key=lambda x: x["r_from_2mass_arcsec"])
        gaia_close_60.sort(key=lambda x: x["r_from_2mass_arcsec"])

        # 3. Reference TESS/lunar period alias checks
        sys_aliases = []
        for label, pref in REF_PERIODS:
            sys_aliases.extend(check_ratio_matches(p_prov, pref, label, max_num=6, max_den=4, tol_frac=0.025))
        # Check integer-day proximity (e.g. near exact integer day for ground/space aliasing)
        nearest_int = round(p_prov)
        int_day_err_pct = round(abs(p_prov - nearest_int) / nearest_int * 100.0, 4)

        # 4. Published rotation period comparison (Lu+2024 for TIC 352956243)
        rot_aliases = []
        lu_hit = lu24_by_tic.get(tic)
        if lu_hit:
            prot = ffloat(lu_hit.get("Prot"))
            if prot:
                rot_aliases.append({
                    "source": "Lu+2024 (2024NatAs...8..223L)",
                    "Prot_d": round(prot, 5),
                    "P_prov_over_Prot": round(p_prov / prot, 5),
                    "harmonic_hits_2.5pct": check_ratio_matches(p_prov, prot, "Lu24_Prot", max_num=6, max_den=4, tol_frac=0.025),
                })

        # 5. Neighbor variable/EB period matches within 120 arcsec
        neigh_var_matches = []
        s2b_t = s2b_by_tic.get(tic, {})
        for tbl in s2b_t.get("hits_120as", []):
            for row in tbl.get("rows", []):
                # Extract period or 1/Freq
                p_n = ffloat(row.get("Period")) or ffloat(row.get("Per"))
                if p_n is None and row.get("Freq"):
                    fq = ffloat(row.get("Freq"))
                    if fq and fq > 0:
                        p_n = 1.0 / fq
                if p_n and p_n > 0:
                    m_hits = check_ratio_matches(p_prov, p_n, f"{tbl['table']}:{row.get('Name') or row.get('Source') or row.get('ASASSN-V')}", max_num=6, max_den=4, tol_frac=0.03)
                    neigh_var_matches.append({
                        "table": tbl["table"],
                        "id": row.get("Name") or row.get("Source") or row.get("ASASSN-V"),
                        "sep_arcsec": ffloat(row.get("_r")),
                        "type": row.get("Type") or row.get("ModelType") or row.get("Class"),
                        "mag": row.get("max") or row.get("magModRef") or row.get("Vmag"),
                        "P_neigh_d": round(p_n, 6),
                        "P_prov_over_P_neigh": round(p_prov / p_n, 5),
                        "harmonic_hits_3pct": m_hits,
                    })

        # 6. Supplemental VizieR query (IJspeert+2021, Shan+2024, GCNS)
        supp_hits = []
        if ra_g is not None and dec_g is not None:
            try:
                time.sleep(0.4)
                r = SESSION.get(
                    VIZIER_ASU,
                    params={
                        "-source": ",".join(supp_cats),
                        "-c": f"{ra_g:.6f} {dec_g:+.6f}",
                        "-c.rs": "15",
                        "-out.max": "5",
                        "-out.add": "_r",
                    },
                    timeout=25,
                )
                r.raise_for_status()
                supp_hits = parse_asu(r.text)
            except Exception as e:
                supp_errors.append({"step": f"supp_{tic}", "error": str(e)[:120]})

        rec = {
            "tic": tic,
            "gaia_resolved": t["gaia_resolved"],
            "twomass": t["twomass"],
            "p_prov_d": p_prov,
            "Tmag": t_mag,
            "Gmag": g_mag,
            "BP_RP": bprp,
            "Plx_mas": plx,
            "dist_pc": round(1000.0 / plx, 2) if plx and plx > 0 else None,
            "M_G": round(mg_abs, 3) if mg_abs is not None else None,
            "M_G_ms_approx": round(mg_ms, 3) if mg_ms is not None else None,
            "delta_M_G_bright_mag": delta_mg_bright,
            "RUWE": ruwe,
            "epsi_mas": epsi,
            "sepsi": sepsi,
            "IPDfmp": ipdfmp,
            "IPDgofha": ipdgofha,
            "n_gaia_21as": len(gaia_close_21),
            "n_gaia_60as_dG_le_5": len(gaia_close_60),
            "n_tic_21as": len(tic_close_21),
            "n_tic_60as_excl_self": max(0, len(t.get("tic82_neighbors_60as", [])) - 1),
            "sum_tic_flux_ratio_21as": round(tic_fr_21, 4),
            "sum_tic_flux_ratio_60as": round(tic_fr_60, 4),
            "sum_gaia_flux_ratio_21as": round(total_flux_ratio_21, 4),
            "sum_gaia_flux_ratio_60as": round(total_flux_ratio_60, 4),
            "tic_neighbors_21as": tic_close_21,
            "tic_neighbors_60as_bright": tic_close_60[:8],
            "gaia_neighbors_21as": gaia_close_21,
            "gaia_neighbors_60as_bright": gaia_close_60[:8],
            "sys_period_aliases_2.5pct": sys_aliases,
            "nearest_int_day_err_pct": int_day_err_pct,
            "published_rot_comparison": rot_aliases,
            "neighbor_var_period_checks_120as": neigh_var_matches,
            "supp_vizier_hits": supp_hits,
        }
        out["targets"].append(rec)
        print(
            f"TIC {tic} (P={p_prov:.3f}d, T={t_mag}, d={rec['dist_pc']}pc): "
            f"RUWE={ruwe} sepsi={sepsi} dMG={delta_mg_bright:+.2f} | "
            f"t21={len(tic_close_21)} (frT21={rec['sum_tic_flux_ratio_21as']}) g21={len(gaia_close_21)} (frG21={rec['sum_gaia_flux_ratio_21as']}) t60_br={len(tic_close_60)} | "
            f"sys_alias={[(x['ref'], x['ratio_expr'], x['rel_err_pct']) for x in sys_aliases[:2]]} | "
            f"supp={[x['table'] for x in supp_hits]}"
        )

    with open("data/04_alias_neighbor_traps.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Scrubbed {n_scrub} phase fields from 02b. Zenodo last retry: {zenodo_last_retry}. Errors: {len(supp_errors)}")


if __name__ == "__main__":
    main()
