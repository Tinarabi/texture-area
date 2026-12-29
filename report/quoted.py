"""Recompute the publication's numbers without running a simulation."""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import alias

MAIN = 'blind/results.json'
ROWS = 'blind/rows.csv'
LATER = 'blind/followup.json'
PHASE = 'phase/sweep.csv'
facts = {}


def read(path):
    return json.loads((ROOT/path).read_text())


def rows(path):
    with (ROOT/path).open() as stream:
        return list(csv.DictReader(stream))


def add(key, value, text=None, source=MAIN):
    assert key not in facts
    facts[key] = dict(value=value, text=str(value) if text is None else text,
                      meaning=key, file=source)


results = read(MAIN)
cases = {r['id']: r for r in results['conditions']}
primary = [r for r in rows(ROWS) if r['rung']=='as set']
add('primary fits', len(primary), source=ROWS)
inside = [r for r in primary if cases[r['condition']]['inside_assumption'] and r['status']=='resolved']
good = sum(abs(float(r['rel_error']))<=results['rule']['budget'] for r in inside)
add('within tolerance among resolved in band', [good,len(inside)], f'{good} of {len(inside)}', ROWS)
worst = max(abs(float(r['rel_error'])) for r in inside)
add('largest absolute relative error in band', worst, f'{100*worst:.2f}%', ROWS)
for key,c in cases.items():
    first = c['rungs']['as set']
    for k in ['resolved','unresolved','within_budget','false_resolutions']:
        add(key+' '+k,first[k])
    if first['resolved']:
        precision = 1 if first['worst_error']>.1 else 2
        add(key+' maximum absolute relative error',first['worst_error'],f"{100*first['worst_error']:.{precision}f}%")
        low,high = first['interval_95']
        add(key+' score interval', [low,high], f'{100*low:.2f}% to {100*high:.2f}%')
    for name,r in c['rungs'].items():
        add(key+' hidden wave count '+name,r['hidden']['count'])
        add(key+' refusals '+name,r['unresolved'])
    if key in ['C5','C7']:
        pick = [r for r in primary if r['condition']==key]
        e = [-100*float(r['rel_error']) for r in pick]
        residual = [float(r['residual_nm']) for r in pick]
        digits = int(key=='C7')
        add(key+' residual range in nm',[min(residual),max(residual)],
            f'{min(residual):.{digits}f} to {max(residual):.{digits}f} nm',ROWS)
        limit = alias.RESIDUAL_FACTOR*c['noise_sd_nm']+alias.RESIDUAL_FLOOR
        add(key+' refusal threshold in nm',limit,f'{limit:.2f} nm')
        add(key+' shortfall range in percent',[min(e),max(e)],f'{min(e):.1f}% to {max(e):.1f}%',ROWS)
        add(key+' largest shortfall in percent',max(e),f'{max(e):.3f}%',ROWS)
extra = [(v-1)*100 for v in cases['C5']['true_ratio']]
add('C5 excess area in percent',extra,f'{extra[0]:.1f} to {extra[1]:.1f}%')
power = cases['C5']['power_outside_assumed']
add('C5 largest share of power beyond limit',power,f'{100*power:.2f}%')
add('noise refusals across all fits',sum(r['reason']=='noise would add too much area' for r in rows(ROWS)),source=ROWS)
mesh = max(abs(float(r[k])/float(r['true_ratio'])-1) for r in rows('blind/surfaces.csv')
           for k in ('mesh_512','mesh_512_opposite'))
add('maximum absolute relative error of triangles',mesh,f'{mesh*100:.3f}%','blind/surfaces.csv')
pair = results['pair']
for r in pair['area']:
    add(f"area ratio at {r['frequency']} cycles per micrometre", r['elliptic'], f"{r['elliptic']:.3f}")
for r in pair['refined']:
    add(f"partner for pitch {r['pitch_um']} in micrometres", [r['partner_cycles_per_um'], r['partner_area_ratio']],
        f"{r['partner_cycles_per_um']} cycles/µm, area {r['partner_area_ratio']:.3f}")
gap = pair['shifted'][2]['same_phase_difference_um']*1000
add('quarter pitch shift largest difference in nm', gap, f'{gap:.0f} nm')
a,b = pair['pixel'][0]['gains']
add('pixel gain for slow and fast waves', [a,b], f'{a:.3f} and −{-b:.3f}')
ripple = cases['C7']['added_component']
add('folded horizontal cycles',ripple['kx']-round(results['footprint_um']/cases['C7']['rungs']['as set']['scans'][0][0]))
for r in read(LATER)['rows']:
    k = r['condition']+' exploratory '+r['rung']
    add(k+' limit in cycles',r['assumed_modes'],source=LATER)
    add(k+' within tolerance',r['within_budget'],source=LATER)
    if r['resolved']:
        add(k+' worst relative error',r['worst_error'],f"{100*r['worst_error']:.3f}%",LATER)
r = next(r for r in rows(PHASE) if r['treatment']=='point samples' and r['samples_per_period']=='2.0' and r['wavelength_um']=='2.0')
for k in ('true','least','most'):
    add('two samples per period '+k,float(r[k]),f"{float(r[k]):.3f}",PHASE)

design = read('blind-settings.json')
settings = [0,1,2,5,8,16,17,40,64,95,100,250,512,720,0.125,0.25,0.5,1.125,1.5,2.5]
for c in design['conditions']:
    settings.extend(c[k] for k in ['surface_modes_K','assumed_modes','noise_sd_nm','rms_nm'])
    for s in c['scans']:
        settings.extend([s['samples_per_side'], s['origin_um']])
settings.extend(ripple[k] for k in ['kx','ky','ripple_rms_nm'])
doc = dict(numbers=facts, settings=sorted({int(x) if int(x)==x else x for x in settings}))
path = HERE/'numbers.json'
if '--check' in sys.argv:
    if json.loads(path.read_text()) != doc:
        raise SystemExit('Saved numbers differ from their sources')
else:
    path.write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
print(f'{len(facts)} numbers')
