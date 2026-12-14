"""Regenerate just the dated heading and closed-trial table from the offline trial ledger."""
from pathlib import Path
from datetime import datetime,timezone
import pandas as pd,sys
p=Path('STATUS.md');s=p.read_text()
t=pd.read_csv('tables/trials.csv')
assert not t.passed.any() and len(t)==len(list(Path('reserve').glob('*_result.json')))
def fmt(x):return f'{x:.3f}' if pd.notna(x)else '—'
now=datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
intro=f'Updated {now}. **No planet is confirmed or validated.** None of the {len(t)} completed independent tests met the recovery criteria. No submission is warranted.'
s=s[:s.index('Updated ')]+intro+s[s.index('\n\n## Scope'):]
out=[]
for v in t.itertuples(index=False):
    status='Failed' if pd.notna(v.marginal)else 'Insufficient coverage'
    sec=', '.join(v.sectors.split())
    out.append(f'| [{v.tic}](forecasts/{v.source_id}.json) | {v.period:.9f} | {v.radius_proxy:.2f} | {sec} | {v.events} | {fmt(v.fixed)} | {fmt(v.marginal)} | [{status}](reserve/{v.source_id}_result.json) |')
i=s.index('\n',s.index('| --- | ---:'))+1
s=s[:i]+'\n'.join(out)+s[s.index('\n\n[Prediction]'):]
p.write_text(s)
