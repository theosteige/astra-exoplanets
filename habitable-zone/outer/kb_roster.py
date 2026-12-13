"""Seal whole visits before retrieval. This is an allocation, not a prediction."""
from pathlib import Path
from kb_inventory import write, read, now, digest, OUT as K
import json
def main():
    dst=K/'roster.json'
    assert not dst.exists()
    assert not any((K/name).exists()for name in ('raw','tests','discovery','prospective'))
    files=['kb_inventory.py','kb_cheops.py','kb_split.py','kb_roster.py','overlap.py']
    files += ['kbridge/'+n for n in ('inventory.csv','overlaps.csv','eligible.csv','inventory.json','allocation.json','stars.csv','k2.csv','tess.csv','cheops.csv','k2_prior.csv','metadata/cheops_source.json')]
    doc=json.loads((K/'allocation.json').read_bytes())
    visits=read(K/'tess.csv');campaigns=read(K/'k2.csv');cheops=read(K/'cheops.csv');stars=read(K/'stars.csv')
    assert len(set((x['tic'],x['sector'])for x in visits))==len(visits)
    assert len(set((x['epic'],x['campaign'])for x in campaigns))==len(campaigns)
    for v in visits:
        assert v['role'] in ('reserve','discovery','blocked')
        if v['role']=='reserve':assert not v['history'] and v['legacy']!='discovery'
        if v['role']=='discovery':assert v['legacy']!='test'
        if v['epic']in ('211529065','211663688','211741619'):assert v['role']=='blocked'
    assert len(set(x['tic']for x in stars))==len(stars)==278 and len(cheops)==97
    pub=dict(
      utc=now(),stage='allocation before any new K2 or CHEOPS flux. Previously searched TESS data remain discovery only.',
      files={p:digest(p)for p in files},counts=doc['counts'],
      k2='Only the products in k2.csv with role discovery may be read during search. The same campaign in any reduction is the same data. Reserve the middle campaign of three, the later of two. For split C10 and C11, only products 102 and 112 may be used and the other part is not a reserve.',
      tess='Only rows with role discovery in tess.csv. Previously reserved TESS sectors remain reserved or blocked. Preserve full sectors across cadences and reductions. Additional unconstrained stars reserve the latest unaccessed short cadence visit if available, otherwise a final FFI visit.',
      cheops='All entries in cheops.csv reserved against future forecasts. Only public visit catalog metadata examined.',
      negatives='Search both signs with the same code and anchor recovery of catalogued outer and inner known planets. Selection is exploratory. A signed prediction manifest including negative controls and thresholds is required before opening any tests.',
      units='Forecast epochs in BJD TDB. K2 time BJD minus 2454833 = TESS BTJD plus 2167. Native times are converted to BTJD for discovery.',
      policy='All other independent instruments and unpublished files remain unopened pending a separate forecast. A dual reduction on the same photons is never considered independent recovery.')
    dst.write_text(json.dumps(pub,indent=2,sort_keys=True)+'\n')
    print(digest(dst),len(files),pub['counts'],flush=True)
if __name__=='__main__':main()
