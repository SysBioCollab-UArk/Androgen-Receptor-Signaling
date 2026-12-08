"""
ADT Dose-Response Multi-Panel Plots (v2)
-----------------------------------------
For each observable, produces one figure with 3 rows x 2 columns,
one subplot per ARi dose condition. Each subplot shows:
  - Shaded 5th–95th percentile envelope (fill_between)
  - Solid mean trajectory
  - Experimental data points with error bars (Her2_p_tot, cPAcP_tot, PSA_tot only)

y-axis limits are matched across all 6 subplots in a figure so conditions
are directly comparable. x-axis is limited to 176,400 s = 2.04 days,
the last time point with experimental data.

Reads: SIM_DATA_ADT.csv  (time in days, columns: observable, time, yval_min,
                           yval_max, yval_mean, sim_id)
       Tasseff_2010.csv   (experimental data, time in seconds)
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

SAVE_DIR = os.path.dirname(os.path.abspath(__file__))
EXPT_FILE = os.path.join(os.path.expanduser('~'),
                         'PycharmProjects', 'Androgen-Receptor-Signaling',
                         'DATA', 'Tasseff_2010.csv')

# ── Load simulation data ──────────────────────────────────────────────────────
df = pd.read_csv(os.path.join(SAVE_DIR, 'SIM_DATA_ADT.csv'))

# Time in SIM_DATA_ADT.csv is already in days (0.0 → 10.0)
# If time values are large (>100), they are likely in seconds — convert here.
if df['time'].max() > 100:
    df['time'] = df['time'] / 86400.0

X_MAX_DAYS = 176400 / 86400.0  # 2.0417 days (last experimental data point)

# ── Load experimental data ────────────────────────────────────────────────────
expt = pd.read_csv(EXPT_FILE)
expt['time_days'] = expt['time'] / 86400.0   # convert seconds → days
EXPT_OBS = {'Her2_p_tot', 'cPAcP_tot', 'PSA_tot'}

# ── Plot settings ─────────────────────────────────────────────────────────────
OBSERVABLES = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']
OBS_LABELS = {
    'Her2_p_tot': 'HER2 Phosphorylation',
    'cPAcP_tot':  'cPAcP',
    'ERK_pp_tot': 'Active ERK (pp)',
    'AR_p_tot':   'Phosphorylated AR',
    'PSA_tot':    'PSA',
    'CycD_tot':   'Cyclin D',
}

CONDITION_LABELS = [
    'Control (0 nM ARi)',
    '2.5 nM ARi',
    '5 nM ARi',
    '10 nM ARi',
    '50 nM ARi',
    '100 nM ARi',
]
SIM_COLOR  = '#1E5FA8'   # single color per panel; conditions labeled by title
EXPT_COLOR = '#C0392B'

# ── Generate one figure per observable ───────────────────────────────────────
for obs in OBSERVABLES:
    obs_df = df[df['observable'] == obs]

    # Determine shared y-axis limits across all 6 conditions
    y_all_min = obs_df['yval_min'].min()
    y_all_max = obs_df['yval_max'].max()
    y_pad = 0.05 * (y_all_max - y_all_min)
    ylim = (max(0, y_all_min - y_pad), y_all_max + y_pad)

    fig, axes = plt.subplots(3, 2, figsize=(10, 10), sharey=True)
    fig.suptitle(OBS_LABELS[obs], fontsize=14, fontweight='bold', y=1.01)
    axes_flat = axes.flatten()

    for sim_id, (ax, label) in enumerate(zip(axes_flat, CONDITION_LABELS)):
        cond = obs_df[obs_df['sim_id'] == sim_id].sort_values('time')
        t    = cond['time'].values
        ylo  = cond['yval_min'].values
        yhi  = cond['yval_max'].values
        ymu  = cond['yval_mean'].values

        # Clip to x-axis limit
        mask = t <= X_MAX_DAYS + 1e-9
        t, ylo, yhi, ymu = t[mask], ylo[mask], yhi[mask], ymu[mask]

        ax.fill_between(t, ylo, yhi, color=SIM_COLOR, alpha=0.20)
        ax.plot(t, ymu, '-', color=SIM_COLOR, lw=2.0, label='Mean')

        # Overlay experimental data for the three calibrated observables
        if obs in EXPT_OBS:
            edf = expt[(expt['observable'] == obs) &
                       (expt['time_days'] <= X_MAX_DAYS + 1e-9)]
            ax.errorbar(edf['time_days'], edf['average'],
                        yerr=edf['stderr'],
                        fmt='o', color=EXPT_COLOR, ms=5, lw=1.2,
                        label='Expt data', zorder=5)

        ax.set_title(label, fontsize=10, fontweight='bold')
        ax.set_xlim(0, X_MAX_DAYS)
        ax.set_ylim(ylim)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=8)

        # x-axis label only on bottom row
        if sim_id >= 4:
            ax.set_xlabel('Time (days)', fontsize=9)
        # y-axis label only on left column
        if sim_id % 2 == 0:
            ax.set_ylabel('Amount (relative)', fontsize=9)

        if sim_id == 0:
            ax.legend(fontsize=8, loc='upper left', framealpha=0.7)

    plt.tight_layout()
    figname = os.path.join(SAVE_DIR, f'ADT_multipanel_{obs}.png')
    plt.savefig(figname, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {figname}')

print('Done.')
