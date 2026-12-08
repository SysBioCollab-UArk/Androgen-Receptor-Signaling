"""
Castration multipanel plots.

Reads SIM_DATA_castration.csv and produces one figure per observable.
Each figure shows all 6 DHT dose conditions as shaded confidence bands
(5th-95th percentile) with a solid mean line, so the posterior uncertainty
is visible without cluttering the plot with separate min/max lines.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

SAVE_DIR = os.path.dirname(os.path.abspath(__file__))

df = pd.read_csv(os.path.join(SAVE_DIR, 'SIM_DATA_castration.csv'))
df['time_days'] = df['time']     # already in days (saved as t/86400 in run script)

OBSERVABLES = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']
OBS_LABELS  = {
    'Her2_p_tot': 'HER2 Phosphorylation',
    'cPAcP_tot':  'cPAcP',
    'ERK_pp_tot': 'Active ERK (pp)',
    'AR_p_tot':   'Phosphorylated AR',
    'PSA_tot':    'PSA',
    'CycD_tot':   'Cyclin D',
}

DHT_doses_nM = [10.0, 5.0, 1.0, 0.5, 0.1, 0.0]
DOSE_LABELS  = [
    '10.0 nM (physiological)',
    ' 5.0 nM (50% reduction)',
    ' 1.0 nM (90% reduction)',
    ' 0.5 nM (medical castration)',
    ' 0.1 nM (surgical castrate)',
    ' 0.0 nM (complete deprivation)',
]
DOSE_COLORS = ['#444444', '#1E90FF', '#2ECC71', '#FF8C00', '#9B59B6', '#E74C3C']

for obs in OBSERVABLES:
    fig, ax = plt.subplots(figsize=(8, 5))

    for sim_id, (color, label) in enumerate(zip(DOSE_COLORS, DOSE_LABELS)):
        cond = df[(df['observable'] == obs) & (df['sim_id'] == sim_id)]
        t    = cond['time_days'].values
        ylo  = cond['yval_min'].values
        yhi  = cond['yval_max'].values
        ymu  = cond['yval_mean'].values

        ls = '--' if sim_id == 0 else '-'

        # Shaded confidence band (5th-95th percentile)
        ax.fill_between(t, ylo, yhi, color=color, alpha=0.15)
        # Solid mean line
        ax.plot(t, ymu, ls, color=color, lw=2.0, label=label)

    ax.set_title(f'{OBS_LABELS[obs]}: DHT Castration', fontsize=12, fontweight='bold')
    ax.set_xlabel('Time (days)', fontsize=10)
    ax.set_ylabel('Amount (relative)', fontsize=10)
    ax.set_xlim(0, 10)
    ax.legend(fontsize=8, loc='best', framealpha=0.8)
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=9)

    plt.tight_layout()
    figname = os.path.join(SAVE_DIR, f'castration_{obs}.png')
    plt.savefig(figname, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {figname}')

print('Done.')
