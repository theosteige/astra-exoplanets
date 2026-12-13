"""Lock temporal predictions, data provenance and test criteria before accessing S56+."""
import csv,datetime,json,sys,hashlib,os,math
from pathlib import Path
P=Path('predictions');P.mkdir(exist_ok=True)
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
