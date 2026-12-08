"""
Multi-panel PAcP upregulation plots.

For each observable (Her2_p_tot, PSA_tot, cPAcP_tot), produces one figure
with 8 subplots arranged in 2 rows x 4 columns:
  Row 1: transcription conditions (2x, 3x, 4x, 5x) vs control
  Row 2: translation conditions  (2x, 3x, 4x, 5x) vs control

Each subplot shows:
  - Control envelope edges as dashed gray lines + shaded gray band
  - One condition as a solid colored envelope
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import glob
import os

SAVE_DIR = os.path.dirname(__file__)

def newest(pattern, exclude=''):
    files = [f for f in glob.glob(os.path.join(SAVE_DIR, pattern))
             if not exclude or exclude not in os.path.basename(f)]
    return max(files, key=os.path.getmtime)

df_trans  = pd.read_csv(newest('SIM_DATA_transcription*.csv', exclude='inhibition'))
df_transl = pd.read_csv(newest('SIM_DATA_translation*.csv',   exclude='inhibition'))

# Convert time from seconds to days
for df in [df_trans, df_transl]:
    df['time_days'] = df['time'] / (24 * 3600)

OBSERVABLES = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']
OBS_LABELS  = {
    'Her2_p_tot':  'HER2 Phosphorylation',
    'cPAcP_tot':   'cPAcP',
    'ERK_pp_tot':  'Active ERK (pp)',
    'AR_p_tot':    'Phosphorylated AR',
    'PSA_tot':     'PSA',
    'CycD_tot':    'CyclinD',
}

FOLD_CHANGES    = [2, 3, 4, 5]
CONDITION_COLORS = ['#1E90FF', '#2ECC71', '#FF8C00', '#FF1493']  # blue, green, orange, pink
CONTROL_COLOR    = '#888888'

for obs in OBSERVABLES:
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), sharex=True, sharey=True)
    fig.suptitle(f'{OBS_LABELS[obs]} — PAcP Upregulation', fontsize=14, fontweight='bold', y=1.02)

    for row, (arm_label, df) in enumerate([('Transcription', df_trans), ('Translation', df_transl)]):
        ctrl = df[(df['observable'] == obs) & (df['sim_id'] == 0)]

        for col, (fc, color) in enumerate(zip(FOLD_CHANGES, CONDITION_COLORS)):
            ax = axes[row, col]
            cond = df[(df['observable'] == obs) & (df['sim_id'] == col + 1)]

            t_ctrl = ctrl['time_days'].values
            t_cond = cond['time_days'].values

            ax.plot(t_ctrl, ctrl['yval_min'], '--', color=CONTROL_COLOR, lw=0.8, zorder=2,
                    label='control (5th–95th %ile)')
            ax.plot(t_ctrl, ctrl['yval_max'], '--', color=CONTROL_COLOR, lw=0.8, zorder=2)
            ax.plot(t_ctrl, ctrl['yval_mean'], '--', color=CONTROL_COLOR, lw=2.0, zorder=3,
                    label='control (mean)')

            ax.plot(t_cond, cond['yval_min'], '-', color=color, lw=0.8, zorder=4,
                    label=f'{fc}× {arm_label.lower()} (5th–95th %ile)')
            ax.plot(t_cond, cond['yval_max'], '-', color=color, lw=0.8, zorder=4)
            ax.plot(t_cond, cond['yval_mean'], '-', color=color, lw=2.0, zorder=5,
                    label=f'{fc}× {arm_label.lower()} (mean)')

            ax.set_title(f'{fc}× {arm_label}', fontsize=10)
            ax.set_xlabel('Time (days)', fontsize=9)
            ax.set_ylabel('Amount (relative)' if col == 0 else '', fontsize=9)
            ax.set_xlim(0, 10)
            ax.tick_params(labelsize=8)
            ax.legend(fontsize=7, loc='upper left')
            ax.spines[['top', 'right']].set_visible(False)

    plt.tight_layout()
    figname = os.path.join(SAVE_DIR, f'PAcP_upregulation_multipanel_{obs}.png')
    plt.savefig(figname, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'Saved: {figname}')

print('Done.')
