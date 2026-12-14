"""Report supported Kepler limb darkening grid. Does not evaluate FPP."""
from pathlib import Path
import hashlib,json,csv,sys
import importlib.metadata
def summary(package):
    p=Path(package)
    q={a:hashlib.sha256((p/a).read_bytes()).hexdigest()for a in ('funcs.py','marginal_likelihoods.py','data/ldc_kepler.csv')}
    y=list(csv.DictReader((p/'data/ldc_kepler.csv').open()))
    return dict(version=importlib.metadata.version('triceratops'),inputs=q,logg_max=max(float(v['logg'])for v in y),
         logg_min=min(float(v['logg'])for v in y),n=len(y))
if __name__=='__main__':
    print(json.dumps(summary(sys.argv[1]),indent=2))
