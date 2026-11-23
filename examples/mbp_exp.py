"""Maternal BP experiment
 calibrate Jongen's mother to measured MAP (Dryad, McCarthy 2015) and run the reference
contraction with w_um = 0 and 1.
"""
import sys
import matplotlib.pyplot as plt
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))     

from fetosim.model import simulate as S  # noqa: E402
from fetosim.input import maternal_bp as BP  # noqa: E402
from fetosim import dryad 
R0 = S.params()[S.IDX['M_RTISA']]  
#ref contraction                               
PUT = S.contraction(300, 0.5)                                     

def run_mother(map_target, w_um):
    multiplier = BP.rtisa_mult(map_target)
    abs_m = multiplier * R0
    out, state, ok = S.run(PUT, w_um=w_um, M_RTISA=abs_m)
    res = {
    'map': map_target,
    'mult': multiplier,
    'w_um': w_um,
    'quta_rest': out['q_uta'][0] * 60,
    'po2_a_rest': out['po2_a'][0],
    'min_po2': out['po2_a'].min(),
    'decel': out['fhr'][0] - out['fhr'].min()
    }
    return res, out

#picks the median per group as a representative 
def select_mother(df, group_col='group', map_col='MAP_rest'):

    med = df.groupby(group_col)[map_col].median()
    targets = {'none': med['none'], 'GH': med['GH'], 'PE': med['PE'], 'PE severe': 115.0}
    picks = {}
    for name, target in targets.items():
        grp = name.split()[0]                                    # 'PE severe' -> look in the PE group
        maps = df.loc[df[group_col] == grp, map_col]
        picks[name] = (maps - target).abs().idxmin()
    return picks

#results of above to avoid re-running every time
MOTHERS = {'Jongen default': 80.344, 'none': 93.333, 'GH': 99.333,
           'PE': 101.667, 'PE severe': 115.0}


def make_figure(traces, path='outputs/maternal_bp_figure.png'):
    show = [('Jongen default', 'Jongen default, 80 mmHg', '#2a78d6'),
            ('none', 'Normotensive, 93 mmHg', '#1baf7a'),
            ('PE severe', 'Severe PE, 115 mmHg', '#eb6834')]
    panels = [('fhr', 1, 'FHR (bpm)'), ('q_uta', 60, 'Uterine flow (ml/min)'), ('po2_a', 1, 'Fetal arterial pO$_2$ (mmHg)')]
    fig, axes = plt.subplots(3, 1, figsize=(7, 7.5), sharex=True)
    for ax, (key, scale, ylabel) in zip(axes, panels):
        ax.axvspan(30, 90, color='0.92', zorder=0)
        for name, label, color in show:
            y = traces[(name, 1)][key] * scale
            t = np.arange(len(y)) * 0.1
            ax.plot(t, y, color=color, lw=2, label=label)
        ax.set_ylabel(ylabel)
        ax.grid(axis='y', color='0.9', lw=0.8)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    axes[0].text(60, 1.01, 'contraction', transform=axes[0].get_xaxis_transform(), ha='center', va='bottom',
                 color='0.4', fontsize=9)
    axes[0].legend(frameon=False, fontsize=9, loc='lower right')
    axes[-1].set_xlabel('Time (s)')
    axes[-1].set_xlim(0, 300)
    fig.tight_layout()
    Path(path).parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=200)
    print('saved', path)

if __name__ == '__main__':
    rows, traces = [], {}
    for name, m in MOTHERS.items():
        for w in (0, 1):
            res, out = run_mother(m, w)
            rows.append({'mother': name, **res})
            traces[(name, w)] = out
    table = pd.DataFrame(rows).round(2)
    print(table.to_string(index=False))
    Path('outputs').mkdir(exist_ok=True)
    table.to_csv('outputs/maternal_bp_results.csv', index=False)
    make_figure(traces)
