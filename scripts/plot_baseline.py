"""Plot the aperture change, flow evolution and available passive BTCs."""

import argparse
import json
from pathlib import Path

from scripts.dfn_runner import INSTALL, read_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=INSTALL/'results/baseline')
    parser.add_argument('--destination', type=Path)
    args = parser.parse_args()
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        import numpy as np
    except ImportError as exc:
        raise RuntimeError('Install the optional plotting packages from requirements.txt.') from exc
    root = args.results.resolve()
    summary = json.loads((root/'summary.json').read_text())
    stop = int(summary['reaction_time_s'])
    screen = root/'reaction/Output/screen'
    index = list(read_rows(root/'segment_index.csv'))
    final = {r['segment_id']: r for r in read_rows(screen/f't{stop}.csv')}
    segments = np.array([[[float(r['x1_m'])*100+5, float(r['y1_m'])*100+5],
                          [float(r['x2_m'])*100+5, float(r['y2_m'])*100+5]] for r in index])
    values = np.array([(float(final[r['segment_id']]['b0_m'])-
                        float(final[r['segment_id']].get('physical_b_m', final[r['segment_id']]['b_m'])))*1e6
                       for r in index])
    active = np.array([final[r['segment_id']]['status']=='1' for r in index])
    stages = sorted((root/'tracers').glob('t*/pdf.csv'), key=lambda p: int(p.parent.name[1:]))
    fig, axes = plt.subplots(1, 3 if stages else 2, figsize=(13 if stages else 9, 4))
    axes[0].add_collection(LineCollection(segments, colors='#cccccc', linewidths=.5))
    lines = LineCollection(segments[active], array=values[active], cmap='viridis', linewidths=1.2)
    axes[0].add_collection(lines)
    axes[0].set(xlim=(0,10), ylim=(0,10), aspect='equal', xlabel='x (cm)', ylabel='y (cm)', title=f'Aperture change at {stop:g} s')
    fig.colorbar(lines, ax=axes[0], label=r'$b_0-b$ ($\mu$m)')

    history = list(read_rows(screen/'global.csv'))
    axes[1].plot([float(r['reaction_time_s']) for r in history], [float(r['Q_ratio']) for r in history])
    axes[1].set(xlabel='Reaction time (s)', ylabel='Q(t) / Q(0)', title='Flow evolution')
    axes[1].grid(alpha=.25)
    if stages:
        for path in stages:
            rows = list(read_rows(path))
            x = np.sqrt([float(r['time_lo_s'])*float(r['time_hi_s']) for r in rows])
            y = np.array([float(r['density_per_s']) for r in rows])
            axes[2].loglog(x, np.where(y>0, y, np.nan), label=f"t = {int(path.parent.name[1:]):g} s")
        axes[2].set(xlabel='Travel time (s)', ylabel='PDF (1/s)', title='Passive breakthrough curves')
        axes[2].legend()
        axes[2].grid(alpha=.25)
    destination = args.destination or root/'figures'
    destination.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(destination/f'baseline.{ext}', dpi=200)
    plt.close(fig)
    print(destination/'baseline.png')
