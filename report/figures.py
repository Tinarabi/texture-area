"""Draw every chart of the report and the article from the saved results, and save the exact values beside them."""
import csv
import json
import math
import sys
import numpy as np
import plotstyle
from hand import GREY, calm, heading, note, pointer, ring, save, sheet, words
from plotstyle import FAINT, HERE, INK, MARK, MODEL, RUN, SOFT, figure, table

ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import alias

PALE = '#b3bac6'


def rows(path):
    with (ROOT/path).open() as stream:
        return list(csv.DictReader(stream))


def made(name):
    return rows(f'report/data/{name}.csv')


results = json.loads((ROOT/'blind/results.json').read_text())
cases = {c['id']: c for c in results['conditions']}
fits = rows('blind/rows.csv')
primary = [r for r in fits if r['rung'] == 'as set']
NAMES = dict(zip(cases, ('low band', 'shifted pixels', 'unequal grids', 'noisy pixels', 'weak fine tail', 'line noise', 'hidden ripple')))
SCANS = ('original scan', 'and half step', 'and shifted', 'and quarter step')


def limit(c):
    return cases[c]['noise_sd_nm']*alias.RESIDUAL_FACTOR + alias.RESIDUAL_FLOOR


def pair():
    fig, ax = figure(8.6, 4.2)
    x = np.linspace(0, alias.SIDE/2, 801)
    slow, fast = (1000*alias.height(x, f) for f in alias.PAIR)
    ax.plot(x, fast, color=RUN)
    ax.plot(x, slow, color=MODEL)
    ax.plot(x[::100], slow[::100], 'o', color=INK, ms=8, zorder=5)
    ax.set(xlabel='Position (µm)', ylabel='Height (nm)', xlim=(-.15, 8.15), ylim=(-400, 680), yticks=(-300, 0, 300), title='Two waves pass through every point of the scan')
    note(ax, 'the fast wave:\narea ratio 1.944', (.2, .9), (float(x[191]), float(fast[191])), RUN, bend=.15)
    note(ax, 'the slow one: 1.019', (.53, .87), (2.55, float(np.interp(2.55, x, slow))), MODEL, bend=.12)
    note(ax, 'black dots: all\nthat the scan sees', (.89, .87), (float(x[800]), float(slow[800])), INK, bend=.1)
    save(fig, '03-pair')
    table('03-pair', [dict(x_um=v, slow_nm=a, fast_nm=b, sampled=int(i % 100 == 0)) for i, (v, a, b) in enumerate(zip(x, slow, fast))])


def errors():
    fig, ax = figure(8.8, 4.7)
    ax.axvspan(-2, 2, color='#e3f1ed', lw=0)
    ax.grid(axis='y', visible=False)
    data = []
    for j, c in enumerate(cases):
        for i, r in enumerate(q for q in primary if q['condition'] == c):
            e, y = 100*float(r['rel_error']), j + (i % 16 - 7.5)/28
            out = r['status'] != 'resolved'
            ax.plot(e, y, 'x' if out else 'o', ms=4, mew=.9, alpha=.75, color=SOFT if out else MODEL if abs(e) > 2 else RUN)
            data.append(dict(condition=c, seed=r['seed'], status=r['status'], error_pct=e, row=y))
    ax.set_yticks(range(7), [f'{c}  {n}' for c, n in NAMES.items()])
    ax.set(xlim=(-14.5, 3.2), ylim=(6.7, -.8), xlabel='Error of the area (%)', title='Six kinds of surface behave. The seventh is wrong and accepted')
    note(ax, 'green: the allowed\nerror of 2%', (.56, .87), (-2, .45), MARK, bend=.15)
    note(ax, 'crosses: refused, although\nthe area was close', (.52, .42), (-.45, 4), SOFT, bend=-.15)
    note(ax, 'every one accepted,\nevery one too small', (.38, .16), (-12.1, 6), MODEL, bend=.2)
    save(fig, '06-errors')
    table('06-errors', data)


def intervals():
    fig, ax = figure(8.2, 3.6)
    ax.grid(axis='y', visible=False)
    ax.axvline(95, color=INK, ls='--', lw=1.2)
    data = []
    for c, case in cases.items():
        if case['inside_assumption']:
            r = case['rungs']['as set']
            low, high = (100*v for v in r['interval_95'])
            ax.hlines(len(data), low, high, color=RUN, lw=2.5)
            ax.plot(100*r['fraction_within'], len(data), 'o', color=RUN)
            data.append(dict(condition=c, within=r['within_budget'], resolved=r['resolved'], observed_pct=100*r['fraction_within'], low_pct=low, high_pct=high))
    ax.set_yticks(range(len(data)), [f"{r['condition']}  {NAMES[r['condition']]}" for r in data])
    ax.set(ylim=(6, -2.5), xlim=(93.6, 100.3), xlabel='Accepted areas within 2% (%)', title='64 out of 64 is a perfect score and still a small sample')
    note(ax, 'the target for\nthe count: 95%', (.36, .87), (95, -1.6), INK, bend=.12)
    note(ax, 'the lower ends\nfall just short', (.36, .1), (94.36, 4.06), MODEL, bend=-.2)
    save(fig, '07-intervals')
    table('07-intervals', data)


def residual():
    fig, axes = figure(9.2, 4.1, cols=2)
    data = []
    for ax, c, title in zip(axes, ('C5', 'C7'), ('C5: close areas, refused', 'C7: wrong areas, accepted')):
        for r in primary:
            if r['condition'] == c:
                e, m = 100*float(r['rel_error']), float(r['residual_nm'])
                ax.plot(m, e, 'x' if c == 'C5' else 'o', ms=5, mew=1.1, color=SOFT if c == 'C5' else MODEL)
                data.append(dict(condition=c, seed=r['seed'], residual_nm=m, limit_nm=limit(c), error_pct=e))
        ax.axvline(limit(c), color=INK, ls='--', lw=1.2)
        ax.set(title=title, xlabel='Mismatch of the heights (nm)')
    a, b = axes
    a.set(ylabel='Error of the area (%)', xlim=(0, 21), ylim=(-.3, .02))
    b.set(xlim=(0, 6), ylim=(-14, 1))
    note(a, 'line: refuse\nto the right', (.15, .62), (6.25, -.145), INK, bend=-.2)
    note(a, 'even the worst is\nonly 0.253% off', (.61, .14), (19.8, -.252), MARK, bend=.15)
    note(b, 'line', (.76, .55), (3.55, -5.3), INK, bend=.15)
    note(b, 'small mismatch, no alarm,\n12.3 to 12.8% lost', (.3, .42), (1.72, -12.3), MODEL, size=12, bend=-.15)
    save(fig, '08-residual')
    table('08-residual', data)


def fold():
    """The added ripple of C7 along one side of the patch, and the wave that it is taken for."""
    ripple = cases['C7']['added_component']
    n, side, top = 16, results['footprint_um'], math.sqrt(2)*ripple['ripple_rms_nm']
    kx, seen = ripple['kx'], ripple['kx'] - n
    x = np.linspace(0, side, 1601)
    true, taken = top*np.sin(2*np.pi*kx*x/side), top*np.sin(2*np.pi*seen*x/side)
    fig, ax = figure(9, 4.1)
    ax.plot(x, true, color=RUN, lw=1.6)
    ax.plot(x, taken, color=MODEL, lw=2.4)
    ax.plot(x[::100], true[::100], 'o', color=INK, ms=7, zorder=5)
    ax.set(xlim=(-.25, 16.25), ylim=(-205, 330), yticks=(-150, 0, 150), xlabel='Position along one side of the patch (µm)', ylabel='Height (nm)', title='In C7, 13 waves leave the same marks as 3')
    note(ax, '13 waves: on\nthe surface', (.13, .89), (float(x[31]), float(true[31])), RUN, bend=.15)
    note(ax, '3 waves: what\nthe fit believes', (.47, .89), (9.33, 170), MODEL, bend=-.15)
    note(ax, 'same height at\nevery dot', (.86, .89), (float(x[1400]), float(true[1400])), INK, bend=.15)
    save(fig, '09-fold')
    table('09-fold', [dict(x_um=v, true_nm=a, taken_for_nm=b, sampled=int(i % 100 == 0 and i < 1600)) for i, (v, a, b) in enumerate(zip(x, true, taken))])


def scans():
    fig, ax = figure(8.6, 4.2)
    data = []
    for j, rung in enumerate(cases['C7']['rungs']):
        for i, r in enumerate(q for q in fits if q['condition'] == 'C7' and q['rung'] == rung):
            x, y = j + (i % 16 - 7.5)/40, float(r['residual_nm'])
            ax.plot(x, y, 'o' if r['status'] == 'resolved' else 'x', ms=4.5, mew=1, alpha=.75, color=MODEL if j == 0 else RUN)
            data.append(dict(rung=rung, seed=r['seed'], status=r['status'], residual_nm=y, limit_nm=limit('C7'), column=x))
    ax.axhline(limit('C7'), color=INK, ls='--', lw=1.2)
    ax.set_xticks(range(4), SCANS)
    ax.set(yscale='log', ylim=(1, 300), xlim=(-.5, 3.5), ylabel='Mismatch of the heights (nm)', title='Any second scan breaks the disguise')
    ax.set_yticks([1, 10, 100], ['1', '10', '100'])
    ax.grid(axis='x', visible=False)
    note(ax, 'accepted, all 64', (.13, .37), (0, 1.95), MODEL, bend=.1)
    note(ax, 'refused, all 64,\neach time', (.52, .55), (2, 78), RUN, bend=.12)
    note(ax, 'the line of refusal, 3.55 nm', (.66, .13), (2.35, 3.5), INK, bend=.12)
    save(fig, '11-scans')
    table('11-scans', data)


def hidden():
    points = rows('figures/hidden.csv')
    fig, axes = figure(9.2, 5.2, 2, 2, sharex=True, sharey=True)
    for ax, rung, title in zip(axes.flat, cases['C1']['rungs'], SCANS):
        q = [r for r in points if r['rung'] == rung]
        ax.plot([int(r['kx']) for r in q], [int(r['ky']) for r in q], 'o', ms=2.2 if len(q) > 10 else 6, color=MODEL, mew=0)
        a = np.linspace(0, np.pi, 60)
        ax.fill(6*np.cos(a), 6*np.sin(a), color='#cfe2fa', lw=0)
        ax.set(xlim=(-42, 42), ylim=(-1, 42), aspect='equal', title=f'{title}: {len(q)}')
    fig.supxlabel('Waves across the patch', fontsize=11)
    fig.supylabel('Waves along the patch', fontsize=11)
    note(axes[1, 1], 'blue: what the\nfit allows', (.2, .16), (-6, 2), RUN, size=11, bend=-.12)
    note(axes[1, 1], 'still two', (.3, .4), (-.6, 31), MODEL, size=13, bend=-.15)
    save(fig, '12-hidden')
    table('12-hidden', points)


def wider():
    """Exploratory: the same surfaces and scans, with a limit that covers every wave that is present."""
    later = json.loads((ROOT/'blind/followup.json').read_text())['rows']
    data, place = [], {}
    first = cases['C7']['rungs']['as set']
    data.append(dict(condition='C7', scans='as set', limit_waves=6, simulations=64, resolved=first['resolved'], worst_error_pct=100*first['worst_error'], when='planned'))
    for r in later:
        data.append(dict(condition=r['condition'], scans=r['rung'], limit_waves=r['assumed_modes'], simulations=r['simulations'], resolved=r['resolved'],
                         worst_error_pct='' if r['worst_error'] is None else 100*r['worst_error'], when='exploratory'))
    label = dict(zip(('as set', 'plus half pitch', 'plus shifted', 'plus quarter pitch'), SCANS))
    show = [r for r in data if r['condition'] == 'C7']
    fig, ax = figure(8.8, 3.9)
    for y, r in enumerate(show):
        if r['worst_error_pct'] != '':
            planned = r['when'] == 'planned'
            ax.plot(r['worst_error_pct'], y, 'o', ms=10, color=MODEL if planned else RUN)
            v = r['worst_error_pct']
            ax.text(v*1.35, y, f'{v:.1f}%' if v > 1 else f'{v:.3f}%', va='center', color=INK)
        else:
            ax.text(.0065, y, 'all 64 refused: the scan cannot tell the allowed waves apart', va='center', color=SOFT, fontsize=10)
    ax.axvline(2, color=INK, ls='--', lw=1.2)
    ax.set_yticks(range(len(show)), [f"limit {r['limit_waves']}, {label[r['scans']]}" for r in show])
    ax.set(xscale='log', xlim=(.005, 60), ylim=(4.6, -.9), xlabel='Largest error of the area in C7 (%)', title='With the right limit, points in between are enough')
    ax.set_xticks([.01, .1, 1, 10], ['0.01', '0.1', '1', '10'])
    ax.grid(axis='y', visible=False)
    note(ax, 'allowed: 2%', (.5, .9), (2, .1), INK, bend=-.12)
    note(ax, 'the limit of 14 was chosen\nafter seeing the surfaces', (.83, .27), (.047, 4), MODEL, bend=-.12)
    save(fig, '14-wider')
    table('14-wider', data)


def mesh():
    fig, ax = figure(8.2, 3.9)
    data = []
    for side, colour, marker, label in (('mesh_512', RUN, 'o', 'cut along one diagonal'), ('mesh_512_opposite', INK, 'x', 'cut along the other')):
        part = []
        for r in rows('blind/surfaces.csv'):
            e = 100*(float(r[side])/float(r['true_ratio']) - 1)
            part.append((float(r['true_ratio']), e))
            data.append(dict(condition=r['condition'], seed=r['seed'], diagonal=side, true_ratio=r['true_ratio'], mesh_ratio=r[side], error_pct=e))
        ax.plot(*zip(*part), marker, color=colour, ms=4, mew=.7, label=label)
    ax.set(xlabel='True area / footprint', ylabel='Difference (%)', ylim=(-.031, .004), title='Half a million triangles give the same area')
    ax.legend(loc='lower left', fontsize=10)
    note(ax, 'the largest gap is 0.026%,\nfar below the allowed 2%', (.28, .5), (1.188, -.0248), MARK, bend=-.15)
    save(fig, '15-mesh')
    table('15-mesh', data)


def start():
    data = [r for r in rows('phase/sweep.csv') if r['wavelength_um'] == '2.0' and r['treatment'] == 'point samples']
    fig, ax = figure(8.4, 4.1)
    x, a, b, m = (np.array([float(r[k]) for r in data]) for k in ('samples_per_period', 'least', 'most', 'mean'))
    ax.vlines(x, a, b, color=RUN, lw=3.5)
    ax.plot(x, m, 'o', color=RUN, ms=6)
    ax.axhline(float(data[0]['true']), color=INK, lw=1.2, ls='--')
    ax.set(xscale='log', xlabel='Points per wave', ylabel='Area found / footprint', ylim=(.985, 1.31), title='Where the scan starts can decide the area')
    ax.set_xticks([1, 2, 4, 8, 16, 32, 64], ['1', '2', '4', '8', '16', '32', '64'])
    ax.minorticks_off()
    note(ax, 'the true area: 1.260', (.15, .93), (1.35, 1.2605), INK, bend=.1)
    note(ax, 'one point:\nall flat', (.09, .47), (1, 1.004), MODEL, bend=.12)
    note(ax, 'two points per wave: from\n1.000 to 1.225, depending\non the first point', (.56, .3), (2.05, 1.06), RUN, bend=.15)
    save(fig, '16-start')
    table('16-start', data)


# The article: ink, grey and one or two colours.

def a_pair():
    d = made('03-pair')
    x, slow, fast = (np.array([float(r[k]) for r in d]) for k in ('x_um', 'slow_nm', 'fast_nm'))
    fig, ax = calm(7.2, 3.3)
    ax.plot(x, fast, color=RUN, lw=1.1)
    ax.plot(x, slow, color=INK, lw=1.4)
    ax.plot(x[::100], slow[::100], 'o', color=INK, ms=5.5, clip_on=False, zorder=5)
    ax.set(xlim=(0, 8.05), ylim=(-380, 380), yticks=(-300, 0, 300), xticks=range(9), xlabel='Position (µm)', ylabel='Height (nm)')
    for y, text, colour in ((slow[-1] + 28, 'area 1.019', INK), (slow[-1] - 85, 'area 1.944', RUN)):
        ax.text(8.15, y, text, color=colour, fontsize=10, va='center')
    plotstyle.save(fig, 'a03-pair')


def a_test():
    fig, ax = sheet(7.4, 3.1)
    line = lambda p, colour=INK: ax.plot(*zip(*p), color=colour, lw=.8, solid_capstyle='butt')
    words(ax, 9, 15.8, 'simulated surface,\nevery wave known', size=10)
    line([(17.5, 17), (22, 24)]), line([(17.5, 14.5), (22, 7.5)])
    words(ax, 23, 24, 'slopes of all waves', ha='left'), pointer(ax, (37, 24), (47, 24)), words(ax, 48, 24, 'true area', ha='left')
    words(ax, 23, 7.5, 'heights at a few points,\nwith noise', ha='left'), pointer(ax, (39, 7.5), (43.5, 7.5))
    words(ax, 44.5, 7.5, 'fit of the waves\nbelow a limit', ha='left', color=RUN)
    pointer(ax, (55.5, 9.4), (60, 13.4), RUN), pointer(ax, (55, 23), (60, 18.6)), pointer(ax, (55.5, 6), (60, 4), GREY)
    words(ax, 61, 16, 'compare', size=11, ha='left', color=RUN), words(ax, 61, 3.6, 'refuse', ha='left', color=GREY)
    ax.plot([21, 56], [15.8, 15.8], color=GREY, lw=.7, ls=(0, (5, 4)))
    words(ax, 38.5, 17.6, 'the fit does not see the true area', size=9, color=GREY)
    plotstyle.save(fig, 'a04-test')


def a_errors():
    d = made('06-errors')
    fig, ax = calm(7.2, 3.7)
    ax.axvspan(-2, 2, color='#eef1f5', lw=0)
    for r in d:
        e = float(r['error_pct'])
        ax.plot(e, float(r['row']), 'o', ms=3.4, mew=.7 if r['status'] != 'resolved' else 0, mfc='white' if r['status'] != 'resolved' else None,
                color=GREY if r['status'] != 'resolved' else MODEL if abs(e) > 2 else RUN)
    ax.set_yticks(range(7), [f'{c}  {n}' for c, n in NAMES.items()], color=INK, fontsize=10)
    ax.set(xlim=(-14, 3), ylim=(6.6, -.95), xlabel='Error of the area (%)', xticks=(-12, -8, -4, 0))
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)
    ax.text(0, -.72, 'allowed', color='#6b778c', fontsize=9.5, ha='center', va='center')
    ax.text(-2.3, 4, 'refused', color='#6b778c', fontsize=9.5, ha='right', va='center')
    ax.text(-11.9, 6, 'accepted', color=MODEL, fontsize=9.5, va='center')
    plotstyle.save(fig, 'a06-errors')


def a_residual():
    d = made('08-residual')
    fig, axes = calm(7.2, 3.1, cols=2)
    for ax, c, name in zip(axes, ('C7', 'C5'), ('Hidden ripple (C7)', 'Weak fine tail (C5)')):
        q = [r for r in d if r['condition'] == c]
        ax.plot([float(r['residual_nm']) for r in q], [abs(float(r['error_pct'])) for r in q], 'o', ms=3.6, mew=.7 if c == 'C5' else 0,
                mfc='white' if c == 'C5' else MODEL, color=GREY if c == 'C5' else MODEL, clip_on=False)
        ax.axvline(float(q[0]['limit_nm']), color=INK, lw=.8)
        ax.set(xlim=(0, 21), ylim=(0, 14), xlabel='Mismatch of the heights (nm)', yticks=(0, 4, 8, 12), xticks=(0, 5, 10, 15, 20))
        heading(ax, name)
    axes[0].set_ylabel('Area lost (%)')
    axes[0].text(4.1, 6.5, 'refusal to the right\nof this line', color='#6b778c', fontsize=9.5, va='center')
    axes[0].text(1.7, 11.2, 'accepted', color=MODEL, fontsize=9, va='center', ha='center')
    axes[1].text(13, 1.3, 'refused', color='#6b778c', fontsize=9.5, ha='center')
    plotstyle.save(fig, 'a08-residual')


def a_fold():
    d = [r for r in made('09-fold') if float(r['x_um']) <= 8.0001]
    x, true, taken = (np.array([float(r[k]) for r in d]) for k in ('x_um', 'true_nm', 'taken_for_nm'))
    fig, ax = calm(7.2, 3)
    ax.plot(x, true, color=RUN, lw=1.1)
    ax.plot(x, taken, color=MODEL, lw=1.6)
    ax.plot(x[::100], true[::100], 'o', color=INK, ms=5.5, clip_on=False, zorder=5)
    ax.set(xlim=(0, 8.05), ylim=(-190, 270), yticks=(-150, 0, 150), xlabel='Position along one side (µm)', ylabel='Height (nm)')
    ax.text(.05, 225, '13 cycles over 16 µm, on the surface', color=RUN, fontsize=10)
    ax.text(8, 225, '3 cycles, as the fit reads it', color=MODEL, fontsize=10, ha='right')
    plotstyle.save(fig, 'a09-fold')


def a_hidden():
    points = made('12-hidden')
    fig, axes = calm(7.2, 2.6, cols=2, sharey=True)
    for ax, rung, name in zip(axes, ('as set', 'plus quarter pitch'), ('One scan', 'With a second scan at a quarter of the step')):
        q = [r for r in points if r['rung'] == rung]
        ax.plot([int(r['kx']) for r in q], [int(r['ky']) for r in q], 'o', ms=1.5 if len(q) > 10 else 5, color=MODEL, mew=0, clip_on=False)
        a = np.linspace(0, np.pi, 60)
        ax.fill(6*np.cos(a), 6*np.sin(a), color=RUN, lw=0)
        ax.set(xlim=(-41, 41), ylim=(0, 41), aspect='equal', xticks=(-40, 0, 40), yticks=(0, 40), xlabel='Cycles across the patch')
        heading(ax, f'{name}: {len(q)}')
    axes[0].set_ylabel('Cycles along it')
    plotstyle.save(fig, 'a12-hidden')


if __name__ == '__main__':
    for draw in (pair, errors, intervals, residual, fold, scans, hidden, wider, mesh, start, a_pair, a_test, a_errors, a_residual, a_fold, a_hidden):
        draw()
