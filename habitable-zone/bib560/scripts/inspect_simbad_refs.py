import json

j = json.load(open("./bib560/raw/simbad_refs_rows.json"))
cols = [c["name"] for c in j["metadata"]]
idx = {c: i for i, c in enumerate(cols)}

rows560 = [r for r in j["data"] if r[0] == 7822122]
rows560.sort(key=lambda x: str(x[idx["bibcode"]]), reverse=True)
print("=== Kepler-560 <=2013 ===")
for r in rows560:
    bib = str(r[idx["bibcode"]])
    if int(bib[:4]) <= 2013:
        print(f"  {bib} | N={r[idx['nbobject']]} | id={r[idx['ref_raw_id']]} | {r[idx['title']]}")

key_bibs = {
    "2026AJ....172..121T", "2025A&A...702A..85Z", "2024MNRAS.527.3183M", "2024AJ....167...20Z",
    "2024ApJ...975..109W", "2023MNRAS.520.5283G", "2023ApJ...954L..50E", "2021AJ....162...98B",
    "2021MNRAS.505.1293S", "2019RAA....19...41G", "2019AJ....157..171K", "2018ApJS..234....9O",
    "2017AJ....154..264T", "2017AJ....153..267M", "2017ApJ...835...75J", "2016ApJS..225....9H",
    "2015ApJ...807..170H", "2015ApJ...806...51H", "2014ApJ...784...28K", "2014AJ....147..119C",
    "2014A&A...566A.103L", "2016MNRAS.459.3565V", "2016MNRAS.457.1851R", "2019MNRAS.490.5088M",
}
seen = set()
print("\n=== KEY PAPER ABSTRACTS ===")
for r in j["data"]:
    bib = str(r[idx["bibcode"]])
    if bib in key_bibs and bib not in seen:
        seen.add(bib)
        print(f"\n[{bib}] {r[idx['title']]} (N={r[idx['nbobject']]}, doi={r[idx['doi']]})")
        abs_txt = r[idx["abstract"]] or "(no abstract)"
        print("  ", abs_txt[:650])
