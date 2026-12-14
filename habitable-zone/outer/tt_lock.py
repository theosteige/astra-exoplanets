"""Freeze exact prior discovery-only sector allocations. No new test access."""
from tt_fetch import *
def freeze():
    if S.exists():raise FileExistsError(S)
    chosen=read(V/'primary.csv');allb=read(V/'objects.csv')
    sectors=gzrows(V/'visits.csv.gz')
    paths=['tt_rank.py','tt_roster.py','tt_public.py','tt_reports.py','tt_fetch.py','tt_lock.py','split.sha256.json']+[str(V/p)for p in ['history.json','rank.csv','primary.csv','objects.csv','stars.csv','positions.csv','visits.csv.gz','reports.json']]
    d=dict(utc=utc(),files={n:sha(n)for n in paths},targets=len({r['tic']for r in sectors}),nvisits=len(sectors),primary=len(chosen),context=len(allb)-len(chosen),
       access='Reuse previously opened two-minute discovery visits only, from the unaltered split.csv. No first access to any test sector or auxiliary archive. 437 earlier observation subsets and 103 existing prior cache files require extracted hashes. Reacquire the 511 evicted files by original full-archive SHA-256. If a local copy expires, the same original public archive bytes are also permissible. No substitutes with changed archive hash. Each sector has exactly one role. No other TESS products or new timing archive can be added under this seal.',
       selection='TESS hosts in the original roster. Omit Kepler, EPIC, KOI and K2 host names. Include positive controls and catalogued inner transits expected to yield >=5 events with nominal per-transit S/N >=3 and a low-order commensurability within 6% of the optimistic-zone range. Integer ratios and fractional ratios are in tt_rank.py. Roster is authoritative. TOI and APC flags are not confirmations. Proxy timing sensitivity only ranks these systems.',
       controls='Aspirational timing controls TOI-270 c/d, additional known systems LP 791-18 c, TOI-1266 b/c and TOI-700 c/d. Apply signed shape tests and sign-symmetric timing perturbation controls. Record timing failures and synthetic recovery, especially where TTVs are too small to detect. Check known companion frequencies, stellar rotation aliases, harmonics, timing systematics and catalog contamination.',
       prior='H Company, Skydex, Exofinder screening is input. Initial public ExoFOP metadata retrieval is still running. Review raw metadata, competing reports and literature before deep dynamical follow-up. All code using this list is strictly exploratory. A new timing signal or fitted period does not imply a measured mass, a zone match, public novelty or a planet.',
       reserve='No holdouts are authorized. A new test requires disjointness audit followed by externally timestamped predictions and rules tied to the new data before retrieving any timing or flux measurements.')
    S.write_text(json.dumps(d,sort_keys=True,indent=2)+'\n');verify(sha(S))
    print('discovery inputs',len(paths)+1,sha(S))
if __name__=='__main__':freeze()
