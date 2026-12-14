"""Verify the reproducibility of released follow-up diagnostics."""
import hashlib,json,sys
from pathlib import Path
from sparse_event_search import load,OUT
from nearby_catalog import pin


def run(digest,seal=None):
    load(digest)
    scripts=['sparse_ensemble','sparse_neighbors','sparse_alias','sparse_quarter','sparse_release']
    tables=['counts','injections','known','ensemble','k2124_clock','circle','target_neighbors',
            'alias','quarter','quarter_spectrum','quarter_phases']
    files=[Path(s+'.py') for s in scripts]+[OUT/(s+'.csv') for s in tables]
    files+=[OUT/(s+'.csv.gz') for s in ['single','double','diagnostics','seeds']]
    files+=[OUT/'RESULTS.md']
    manifest={str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in files}
    blob=(json.dumps(manifest,indent=2,sort_keys=True)+'\n').encode()
    if seal is not None and hashlib.sha256(blob).hexdigest()!=seal:raise ValueError('Digest mismatch')
    pin(OUT/'release.json',blob)
    print(hashlib.sha256(blob).hexdigest(),len(files))


if __name__=='__main__':run(*sys.argv[1:])
