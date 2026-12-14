"""Catalog-only orbital-alert and Kepler calendar checks. No individual measurements."""
from scene import *
def collect():
 fields={r['KIC']:r for r in read(D/'metadata.csv')}
 choices=[v for v in read(D/'vet.csv')if not v['flags']]
 ids={w['KIC']for w in choices}|{w['peer']for w in choices if w['peer']}
 pre={k:fields[k]for k in sorted(ids)}
 known={};earlier={};assets={};opened=[]
 for name in ('cumulative','dr25','confirmed'):
  file=K/({'cumulative':'koi.csv.gz','dr25':'tce.csv.gz','confirmed':'ps.csv.gz'}[name])
  assets[file.name]=digest(file.read_bytes())
  rows=read(file)
  if name!='confirmed':found=[v for v in rows if v['kepid']in ids]
  else:
   found=[v for v in rows if v['tic_id'].split()[-1:]in [[r['TIC']]for r in pre.values()if r['TIC']]or v['gaia_dr3_id'].split()[-1:]in [[r['GaiaDR3']]for r in pre.values()]or min(sep(v,m,2000.)for m in pre.values())<8.]
  known[name]=found
  print(name,len(found))
 for survey in ('kepler','temper'):
  arc=D.parent.parent/'astra-exoplanets/habitable-zone'/survey
  f=arc/'roster.csv.gz';assets[f'{survey}/roster.csv.gz']=digest(f.read_bytes())
  for v in read(f):
   if v['KIC']in ids:
    earlier[v['KIC']]=dict(source=survey,train=v['train'],test=v['test'])
  for p in sorted(arc.glob('*/prospective.json')):
   assets[f'{survey}/{p.parent.name}/prospective.json']=digest(p.read_bytes())
   for v in json.loads(p.read_text())['targets']:
    if str(v['KIC'])in ids:opened.append(str(v['KIC']))
 assert not opened and set(earlier)=={w['peer']for w in choices if w['peer']}
 print('Prior schedules',earlier)
 for x in choices:
  k=x['KIC'];j=x['peer']
  if not j:continue
  for name,key in [('train','earlier_t'),('test','earlier_v')]:
   assert set(x[key].split())==set(earlier[j][name].split())&set(x['qset'].split())
 save(D/'prior_calendar.json',dict(assets=assets,earlier=earlier,opened=opened,known=known))
 columns=tap('schema_diag',"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.gaia_source' AND (column_name LIKE 'rv_%' OR column_name='non_single_star')")
 if not columns:return
 names=[v['column_name']for v in columns]
 allowed=[u for u in 'rv_nb_transits rv_chisq_pvalue rv_renormalised_gof rv_assumed_sb2 rv_invalid_reason rv_amplitude_robust non_single_star'.split() if u in names]
 if allowed:
  r=tap('diagnostics',"SELECT source_id,"+','.join(allowed)+' FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(v['source_id']for v in pre.values())+')')
  if r:print('summary',len(r),allowed)
if __name__=='__main__':collect()
