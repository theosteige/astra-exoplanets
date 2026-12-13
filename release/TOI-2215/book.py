"""Build the PDF with per-configuration numbers from the probability audit."""
from pathlib import Path
import csv, json, sys
import typst
D=Path(__file__).resolve().parent
def percent(x):
    # Input is a fraction. Emit percentages with three significant digits.
    a=100.*float(x)
    return (f'{a:.3g}' if a>=.0001 else f'{a:.8f}'.rstrip('0').rstrip('.'))+'%'
def entry(row):
    return {k.lower():percent(row[k])for k in ['FPP','NFPP','FPP_std','NFPP_std','FPP_max','NFPP_max','nf25_max']}
def numbers(draft=False):
    with open(D/'validation/summary.csv')as f:rows=list(csv.DictReader(f))
    seeds={int(r['config'].split('_')[-1]):r for r in rows if not r['config'].startswith('spoc_')}
    table=[]
    pairs=[
     ('Adopted calibration',253099,254099),
     ('Quadratic baseline',253199,254199),
     ('Mask both prior signals',253299,254299),
     ('Additional sky term',253399,254399),
     ('Noise × 1.50',253499,254499),
     ('Gaia-based star',253599,254599),
     ('Weaker SOAR limits',253699,254699),
     ('Brighter neighbors',253799,254799),
     ('Red catalog estimates',253899,254899),
     ('Red, mismatched stars',253999,254999),
     ('Smaller star',255099,256099),
     ('Larger star',255199,256199),
     ('Four-minute bins',255299,256299),
     ('Joint A, omit Sector 94',257099,258099),
     ('Joint B, alter star and trend',257199,258199),
     ('Joint C, extreme inputs',257299,258299)]
    for name,l,r in pairs:
        table.append(name)
        for idx in [l,r]:
            if idx not in seeds:
                if not draft:raise ValueError('Missing run '+str(idx))
                table.extend(['pending']*2)
            else:table.extend([percent(seeds[idx][f])for f in ['FPP','NFPP']])
    def stats(sel):
        data=[a for i,a in seeds.items() if sel(i)]
        return dict(configs=len(data),runs=sum(int(a['runs']) for a in data),
                    high=percent(max(float(a['FPP_max'])for a in data)),
                    near=percent(max(float(a['NFPP_max'])for a in data)),
                    failmean=sum(a['pass_mean']=='False'for a in data),faileach=sum(a['pass_each']=='False'for a in data))
    if not draft:
        from audit import verify
        verify()
        if len(rows)!=45 or len(seeds)!=32:raise ValueError('sensitivity panel incomplete')
    out=dict(table=table,core=entry(seeds[253099]),outer=entry(seeds[254099]),
       whole=stats(lambda i:True),physical=stats(lambda i:i not in [257299,258299]),
       runs=sum(int(a['runs'])for a in rows),configs=len(rows),
       draws=sum(int(a['runs'])*int(a['N'])for a in rows),
       draft=draft)
    out['quadnoise']=str(round(json.loads((D/'validation/fit_quad.json').read_text())['use']))+' ppm'
    extra=[a for i,a in seeds.items() if i in (257299,258299)]
    if draft:out['verdict']='Combined tests still in progress.'
    else:
        count=sum(a['pass_mean']=='False'for a in extra)
        if out['physical']['faileach']:
            raise ValueError('An ordinary stress test misses a limit. Review the text.')
        if out['whole']['faileach']==0:
            out['verdict']='Both thresholds also hold in all ten extreme Joint C trials.'
        else:
            desc=['Both means pass in Joint C, but some runs exceed a limit.',
                  'One aperture mean exceeds a limit in Joint C.',
                  'Both aperture means exceed a limit in Joint C.'][count]
            out['verdict']=f"{desc} The full panel peaks at {out['whole']['high']} and {out['whole']['near']}, respectively."
            if count==1 and float(seeds[258299]['NFPP'])>=.001:
                with open(D/'validation/nearby.csv') as f:
                    row=next(r for r in csv.DictReader(f) if r['config']==seeds[258299]['config']
                             and r['ID']=='6756796546689632128')
                out['outer_se_share']=float(row['share'])
                out['verdict']=f"Joint C exceeds the outer NFPP limit. The SE star accounts for {float(row['share']):.1%} of that mean."
    (D/'evidence.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in out.items()if k not in ['table','outer','core']}))
def build(draft=False):
    numbers(draft)
    name=D/('proof.pdf' if draft else 'TOI-2215.pdf')
    try:
        _,warnings=typst.compile_with_warnings(str(D/'TOI-2215.typ'),output=str(name),root=str(D))
    except typst.TypstError as e:
        print(getattr(e,'diagnostic',e))
        raise SystemExit(1)
    print(name.name,name.stat().st_size,'bytes, warnings',len(warnings))
    for w in warnings[:6]:print(getattr(w,'diagnostic',w))
    if warnings:raise ValueError('typography warning')
if __name__=='__main__':build('--proof' in sys.argv)
