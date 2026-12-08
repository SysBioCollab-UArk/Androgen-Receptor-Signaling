"""
PAcP Restoration Experiment
----------------------------
Uses calibrated PyDREAM parameter samples to simulate what happens when
cPAcP synthesis is increased in the AR signaling model (prostate cancer context).

Three conditions per parameter tested:
  - Control (calibrated model, no change)
  - 2x, 3x, 4x, 5x fold-increase

Two parameters tested separately:
  - kcat_g_cPAcP_RNAp  (transcription rate — how fast the gene makes mRNA)
  - k_terminate_cPAcP  (translation rate — how fast ribosomes make protein)

Observables: Her2_p_tot, PSA_tot, cPAcP_tot
Time window:  10-day DHT stimulation (same as Tasseff 2010 calibration)
"""

import os
import sys
import csv as _csv
import numpy as np
import glob

# ── 1. Point to Dr. Harris's utility modules ──────────────────────────────────
HOME = os.path.expanduser('~')   # works on both Mac (/Users/najahbiggs) and AHPCC (/home/nabiggs)
sys.path.insert(0, os.path.join(HOME, 'TIBD_microenvironment'))

# ── 2. Point to the AR signaling model and PyDREAM output ─────────────────────
#   The model and dreamzs output files live in Androgen-Receptor-Signaling/Tasseff_2010/
PYDREAM_DIR = os.path.join(HOME, 'Androgen-Receptor-Signaling', 'Tasseff_2010')
sys.path.insert(0, PYDREAM_DIR)

# ── 3. Add observables BEFORE importing run_ar_signaling_pydream ──────────────
#   Python caches modules. By importing AR_model first and adding observables,
#   the solver created inside run_ar_signaling_pydream will see all 5 observables.
from AR_model import model
from pysb import Observable
AR   = model.monomers['AR']
ERK  = model.monomers['ERK']
CycD = model.monomers['CycD']
Observable('AR_p_tot',   AR(state='p'))
Observable('ERK_pp_tot', ERK(state='pp'))
Observable('CycD_tot',   CycD())

# NOW import from run_ar_signaling_pydream — solver is created here with 5 observables
from run_ar_signaling_pydream import (expt_data_file, sim_protocols,
                                      custom_priors, no_sample, param_expts_map)
from param_calibration import ParameterCalibration

# ── 4. Build the ParameterCalibration object ──────────────────────────────────
calibrator = ParameterCalibration(model,
                                  expt_data_file,
                                  sim_protocols,
                                  priors=custom_priors,
                                  no_sample=no_sample,
                                  param_expts_map=param_expts_map)

# ── 5. Load and filter the posterior parameter samples ────────────────────────
#   - Discards first 50% (burn-in)
#   - Removes samples with log-likelihood more than 2 std deviations below mean
sample_files = sorted(glob.glob(os.path.join(PYDREAM_DIR,
                                             'dreamzs_5chain_sampled_params_chain_*.npy')))
print(f'Found {len(sample_files)} sampled_params files')

param_samples, log_ps = calibrator.plot_param_dist(
    sample_files,
    cutoff=2,          # threshold: mean - 2*std of log-likelihood
    show_plot=False,
    save_plot=False    # don't save histogram plots during this run
)
print(f'Filtered posterior samples shape: {param_samples.shape}')

# Subsample for computational tractability — 2000 samples is sufficient to
# represent the posterior distribution of trajectories for perturbation plots.
MAX_SAMPLES = 2000
if param_samples.shape[0] > MAX_SAMPLES:
    rng = np.random.default_rng(42)
    idx = rng.choice(param_samples.shape[0], size=MAX_SAMPLES, replace=False)
    param_samples = param_samples[idx]
    log_ps = log_ps[idx]
    print(f'Subsampled to {MAX_SAMPLES} posterior samples for simulation')

# ── 6. Find the column indices for the two cPAcP synthesis parameters ─────────
param_names = [calibrator.model.parameters[i].name
               for i in calibrator.parameter_idxs]

def get_col_idx(param_name):
    """Return the column index in param_samples for the named parameter."""
    p_idx = param_names.index(param_name)
    return calibrator.samples_idxs[0][p_idx]

col_transcription = get_col_idx('kcat_g_cPAcP_RNAp')   # transcription rate
col_translation   = get_col_idx('k_terminate_cPAcP')    # translation rate

print(f'kcat_g_cPAcP_RNAp  → column {col_transcription} in param_samples')
print(f'k_terminate_cPAcP  → column {col_translation}   in param_samples')

# ── 7. Build augmented param_samples and samples_idxs for each condition ──────
#
#   plot_timecourses uses ONE shared param_samples array across all conditions.
#   For each condition n, it reads: param_values = 10 ** sample[samples_idxs[n]]
#
#   Strategy: append extra columns to param_samples containing the log10-shifted
#   values, then point each condition's samples_idxs entry to the right column.
#
#   In PyDREAM, parameters are stored as log10 values, so multiplying by N
#   means adding log10(N) to the relevant column.

fold_changes = [2, 3, 4, 5]
n_base_cols  = param_samples.shape[1]   # 418 sampled parameters
base_idxs    = list(calibrator.samples_idxs[0])  # [0, 1, ..., 417]

# Build augmented samples matrix: append shifted columns at the end
#   cols 418–421: kcat_g_cPAcP_RNAp × 2, 3, 4, 5
#   cols 422–425: k_terminate_cPAcP  × 2, 3, 4, 5
extra_cols = []
for fc in fold_changes:
    extra_cols.append((param_samples[:, col_transcription] + np.log10(fc)).reshape(-1, 1))
for fc in fold_changes:
    extra_cols.append((param_samples[:, col_translation]   + np.log10(fc)).reshape(-1, 1))

augmented_samples = np.hstack([param_samples] + extra_cols)
print(f'Augmented param_samples shape: {augmented_samples.shape}')

def make_shifted_idxs(base_idxs, original_col, new_col):
    """Return a copy of base_idxs with every occurrence of original_col replaced."""
    idxs = list(base_idxs)
    idxs = [new_col if v == original_col else v for v in idxs]
    return idxs

# --- Transcription condition index lists ---
transcription_samples_idxs = [base_idxs]   # control
transcription_labels        = ['control']
for j, fc in enumerate(fold_changes):
    new_col = n_base_cols + j                # cols 418, 419, 420, 421
    transcription_samples_idxs.append(make_shifted_idxs(base_idxs, col_transcription, new_col))
    transcription_labels.append(f'{fc}x transcription')

# --- Translation condition index lists ---
translation_samples_idxs = [base_idxs]     # control
translation_labels        = ['control']
for j, fc in enumerate(fold_changes):
    new_col = n_base_cols + len(fold_changes) + j   # cols 422, 423, 424, 425
    translation_samples_idxs.append(make_shifted_idxs(base_idxs, col_translation, new_col))
    translation_labels.append(f'{fc}x translation')

# ── 8. Set up the simulation time span (10-day window) ────────────────────────
tspan_days = np.linspace(0, 10 * 24 * 3600, 101)   # 0–10 days in seconds
observables = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']

# ── 9. Run simulations ─────────────────────────────────────────────────────────
SAVE_DIR = os.path.dirname(__file__)   # saves plots to Research Papers folder

n_t = len(transcription_samples_idxs)   # 5 conditions
n_l = len(translation_samples_idxs)     # 5 conditions

def _save_with_mean(protocols, tspan, samples, parameter_idxs,
                    samples_idxs_list, observables, save_path):
    base_pv = np.array([p.value for p in model.parameters])
    if not isinstance(protocols, list):
        protocols = [protocols] * len(samples_idxs_list)
    rows = []
    for sim_id, (protocol, idxs) in enumerate(zip(protocols, samples_idxs_list)):
        print(f'\nMean pass: condition {sim_id + 1}/{len(samples_idxs_list)}')
        yvals_dict = {obs: [] for obs in observables}
        n_removed = 0
        for i, sample in enumerate(samples):
            pv = base_pv.copy()
            pv[parameter_idxs] = 10 ** sample[idxs]
            output = protocol.run(tspan, pv)
            if np.any(np.isnan(output[observables[0]])):
                n_removed += 1
                continue
            for obs in observables:
                yvals_dict[obs].append(output[obs])
            if (i + 1) % 200 == 0:
                print(i + 1, end=' ', flush=True)
        print(f' done ({n_removed} NaN outputs skipped)')
        for obs in observables:
            yvals = np.array(yvals_dict[obs])
            ymin  = np.percentile(yvals, 5,  axis=0)
            ymax  = np.percentile(yvals, 95, axis=0)
            ymean = np.mean(yvals, axis=0)
            for t, lo, hi, mu in zip(tspan / 86400, ymin, ymax, ymean):
                rows.append([obs, t, lo, hi, mu, sim_id])
    with open(f'{save_path}.csv', 'w', newline='') as f:
        w = _csv.writer(f)
        w.writerow(['observable', 'time', 'yval_min', 'yval_max', 'yval_mean', 'sim_id'])
        w.writerows(rows)
    print(f'Saved: {save_path}.csv')

print('\n=== Running TRANSCRIPTION perturbation simulations ===')
calibrator.plot_timecourses(
    model,
    tspans         = [tspan_days] * n_t,
    sim_protocols  = [sim_protocols[0]] * n_t,
    param_samples  = augmented_samples,
    parameter_idxs = calibrator.parameter_idxs,
    observables    = [observables] * n_t,
    samples_idxs   = transcription_samples_idxs,
    exp_data       = None,
    show_plot      = False,
    save_plot      = SAVE_DIR,
    separate_plots = False,
    xlabel         = 'time (s)',
    ylabels        = [['amount (relative)'] * len(observables)] * n_t,
    leg_labels     = [[label] * len(observables) for label in transcription_labels],
    save_sim_data  = False
)
print('Transcription perturbation simulations DONE')
_save_with_mean(
    sim_protocols[0], tspan_days, augmented_samples, calibrator.parameter_idxs,
    transcription_samples_idxs, observables,
    os.path.join(SAVE_DIR, 'SIM_DATA_transcription')
)

print('\n=== Running TRANSLATION perturbation simulations ===')
calibrator.plot_timecourses(
    model,
    tspans         = [tspan_days] * n_l,
    sim_protocols  = [sim_protocols[0]] * n_l,
    param_samples  = augmented_samples,
    parameter_idxs = calibrator.parameter_idxs,
    observables    = [observables] * n_l,
    samples_idxs   = translation_samples_idxs,
    exp_data       = None,
    show_plot      = False,
    save_plot      = SAVE_DIR,
    separate_plots = False,
    xlabel         = 'time (s)',
    ylabels        = [['amount (relative)'] * len(observables)] * n_l,
    leg_labels     = [[label] * len(observables) for label in translation_labels],
    save_sim_data  = False
)
print('Translation perturbation simulations DONE')
_save_with_mean(
    sim_protocols[0], tspan_days, augmented_samples, calibrator.parameter_idxs,
    translation_samples_idxs, observables,
    os.path.join(SAVE_DIR, 'SIM_DATA_translation')
)

print('\nAll simulations complete. Plots saved to:', SAVE_DIR)
