"""Figures of the blinded test, from blind/. Writes figures/ with the plotted values beside them."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import alias as a
import blind

HERE = Path(__file__).resolve().parent
OUT = HERE/'figures'
TEAL, RUST, GREY = '#08686c', '#a23d15', '#6b7b7e'
plt.rcParams.update({'svg.hashsalt': 'blind', 'svg.fonttype': 'none', 'font.size': 10, 'figure.facecolor': '#faf9f3',
                     'axes.facecolor': '#faf9f3', 'axes.spines.top': False, 'axes.spines.right': False})


def save(fig, name):
    fig.savefig(OUT/f'{name}.svg', metadata={'Date': None, 'Creator': None})
    fig.savefig(OUT/f'{name}.png', dpi=170, metadata={'Software': None})
    plt.close(fig)


def errors():
    with (HERE/'blind'/'rows.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    ids = sorted({r['condition'] for r in rows})
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6), sharey=True, sharex=True, layout='constrained')
    for ax, rung, title in zip(axes, ('as set', 'plus quarter pitch'),
                               ("The condition's scans", 'Plus a scan at a quarter of the pitch')):
        ax.axvspan(-2, 2, color='#d3dbd8', zorder=0)
        for y, c in enumerate(ids):
            mine = [r for r in rows if r['condition'] == c and r['rung'] == rung]
            for i, r in enumerate(mine):
                x, yy = 100*float(r['rel_error']), y-.3+.6*(i % 16)/15
                if r['status'] == 'resolved':
                    ax.plot(x, yy, 'o', ms=3, mew=0, color=TEAL if abs(x) <= 2 else RUST)
                else:
                    ax.plot(x, yy, 'x', ms=3.5, mew=.7, color=GREY)
            n = sum(r['status'] == 'resolved' for r in mine)
            ax.text(-9, y, f'{n} of {len(mine)} resolved', va='center', fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel('error of the reported area (%)')
    axes[0].set_yticks(range(len(ids)), ids)
    axes[0].set_xlim(-16, 3)
    axes[0].invert_yaxis()
    fig.suptitle('Simulated blinded surfaces, 64 per condition. Dot: resolved. Cross: refused, at the value the fit gave',
                 fontsize=10)
    save(fig, 'errors')


def hidden():
    settings = json.loads((HERE/'blind-settings.json').read_text())
    a.SIDE = float(settings['footprint_um'])
    c = settings['conditions'][0]
    rungs = blind.ladder(blind.scan_tuple(c, a.SIDE))
    titles = ('one scan every 1 μm', 'plus a 0.5 μm scan', 'plus a 1 μm scan shifted 0.25 μm', 'plus a 0.25 μm scan')
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True, sharey=True, layout='constrained')
    points = []
    for ax, (name, scan), title in zip(axes.flat, rungs.items(), titles):
        q = blind.hidden_waves(c['assumed_modes'], c['acquisition'], scan)
        points += [dict(condition=c['id'], rung=name, kx=int(x), ky=int(y)) for x, y in q]
        ax.plot(q[:, 0]/a.SIDE, q[:, 1]/a.SIDE, '.', ms=2.5, color=RUST)
        k = c['assumed_modes']/a.SIDE
        ax.add_patch(plt.matplotlib.patches.Wedge((0, 0), k, 0, 180, color=TEAL, alpha=.5))
        ax.set_title(f'{title}: {len(q)} hidden', fontsize=10)
        ax.set_aspect('equal')
        ax.set_xlim(-2.6, 2.6)
        ax.set_ylim(-.1, 2.6)
    for ax in axes[1]:
        ax.set_xlabel('cycles per μm along x')
    for ax in axes[:, 0]:
        ax.set_ylabel('cycles per μm along y')
    fig.suptitle(f"Waves that can leave no trace, condition {c['id']}. Half disc: the assumed limit. Searched to 2.5 cycles/μm",
                 fontsize=10)
    save(fig, 'hidden')
    blind.table(OUT/'hidden.csv', points)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    errors()
    hidden()
