import glob
import json
import os

# 1. Consolidate all provenance files
prov_files = sorted(glob.glob("./bib560/provenance_*.json"))
all_prov = []
by_service = {}
failures = []
for pf in prov_files:
    items = json.load(open(pf))
    for it in items:
        it["source_log"] = pf
        all_prov.append(it)
        svc = it.get("service", "unknown")
        s = by_service.setdefault(svc, {"requests": 0, "ok": 0, "errors": 0, "bytes": 0})
        s["requests"] += 1
        s["bytes"] += int(it.get("bytes") or 0)
        if it.get("error"):
            s["errors"] += 1
            failures.append({"service": svc, "url": it.get("url"), "note": it.get("note") or it.get("key") or it.get("catalog"), "error": it.get("error")})
        else:
            s["ok"] += 1

# Compute disk usage under ./bib560
total_disk = 0
file_list = []
for root, _, files in os.walk("./bib560"):
    for fn in sorted(files):
        p = os.path.join(root, fn)
        sz = os.path.getsize(p)
        total_disk += sz
        file_list.append((p, sz))

# Pure math: rotation-orbit stroboscopic beats & trial-rotation ratios
Pb = 18.477627
Pt = 30.35781834
Pttv = 426.67

math_summary = {
    "Pb_d": Pb,
    "Pt_d": Pt,
    "Pttv_d": Pttv,
    "ratio_Pt_Pb": round(Pt / Pb, 6),
    "mmr_5_3_delta": round((Pt / Pb) / (5/3) - 1, 6),
    "mmr_5_3_superperiod_d": round(1.0 / abs(5.0 / Pt - 3.0 / Pb), 4),
    "trial_aliases_d": {k: round(Pt * v, 6) for k, v in [("1/3", 1/3), ("1/2", 0.5), ("2/3", 2/3), ("1", 1.0), ("3/2", 1.5), ("2", 2.0), ("3", 3.0)]},
    "stroboscopic_beats_Pb_vs_Prot": {},
    "Prot_for_426d_stroboscopic_beat": {},
}
for prot in [49.10, 49.43, 49.93, 50.81, 51.00]:
    # Stroboscopic alias of Prot sampled at Pb: f_alias = min |1/Prot - k/Pb| or |m/Prot - 1/Pb|
    # Specifically, spot-crossing beat at n*Pb ~ m*Prot -> f_beat = |n/Prot - m/Pb|
    beats = {}
    for m in [1, 2, 3]:
        # find nearest integer n to m*Prot/Pb
        n = round(m * prot / Pb)
        fb = abs(m / Pb - n / prot) if False else abs(1.0 / (prot / m) - round(Pb / (prot / m)) / Pb)
        # Simpler: phase advance per transit = Pb / (Prot/m) mod 1
        frac = (Pb * m / prot) % 1.0
        dphi = min(frac, 1.0 - frac)
        p_beat = Pb / dphi if dphi > 0 else float("inf")
        beats[f"Prot/{m}={prot/m:.2f}d"] = round(p_beat, 2)
    math_summary["stroboscopic_beats_Pb_vs_Prot"][f"Prot={prot:.2f}d"] = beats

# What Prot values give a 426.67 d stroboscopic beat with Pb=18.477627 d?
# Pb / Prot = k +/- Pb/426.67 -> Prot = Pb / (k +/- 0.0433066) or m*Pb / (n +/- Pb/426.67)
for m_spots in [1, 2]:
    # phase advance per Pb = m_spots * Pb / Prot = integer + delta_phi, delta_phi = Pb/426.67 = 0.0433066
    # Wait: for Prot ~ 50 d, Pb/Prot ~ 0.369 -> closest rational 1/3 (0.3333) or 2/5 (0.400) or 3/8 (0.375)
    # After 3 orbits (55.43 d) vs 1 Prot: 1/|3/Prot - 1/Pb|? No, 1/|1/Prot - 1/(3*Pb)| = 3*Pb*Prot / |3*Pb - Prot|
    p_3orb = 3 * Pb  # 55.43288 d
    prot_minus = 1.0 / (1.0 / p_3orb + 1.0 / Pttv)
    prot_plus = 1.0 / (1.0 / p_3orb - 1.0 / Pttv)
    math_summary["Prot_for_426d_stroboscopic_beat"][f"3Pb={p_3orb:.2f}d_beat"] = [round(prot_minus, 2), round(prot_plus, 2)]

consolidated = {
    "summary_by_service": by_service,
    "total_requests": len(all_prov),
    "total_network_bytes": sum(v["bytes"] for v in by_service.values()),
    "total_disk_bytes_before_report": total_disk,
    "failures": failures,
    "math_diagnostics": math_summary,
    "requests": all_prov,
}
with open("./bib560/provenance.json", "w") as f:
    json.dump(consolidated, f, indent=2)

print("=== NETWORK & DISK SUMMARY ===")
print(json.dumps(by_service, indent=2))
print(f"Total requests: {len(all_prov)}, Total network bytes: {consolidated['total_network_bytes']} ({consolidated['total_network_bytes']/1e6:.3f} MB)")
print(f"Total disk bytes under ./bib560: {total_disk} ({total_disk/1e6:.3f} MB)")
print("\n=== FAILURES ===")
for fl in failures:
    print(" ", fl)
print("\n=== MATH DIAGNOSTICS ===")
print(json.dumps(math_summary, indent=2))
