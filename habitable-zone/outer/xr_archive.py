"""Validate original XR archive plus calendar-only supplement without any external reading."""
import hashlib, json, os, sys
from pathlib import Path
root=Path(__file__).resolve().parent
original="7470e139957a8151b150805d847dc2ccfe78e95272c746026261863c113b5d40"
calendar="bb6640a21179a6e514c06f6b4ec8d9468c0c5df456dd6d5f5acdd3052d8783fa"
def validate():
    record=json.loads((root/'xr_addendum.json').read_bytes())
    if record['files']['ropes/conditional/calendar.csv']!=calendar or record['files']['xr_manifest.json']!=original:
        raise ValueError('receipt')
    for key,h in record['files'].items():
        p=root/key
        if p.is_symlink() or not p.resolve().is_relative_to(root) or hashlib.sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError(key)
    print('supplement',len(record['files']),flush=True)
if __name__=='__main__':
    validate()
    import xr_replay
    xr_replay.main(sys.argv[1])
