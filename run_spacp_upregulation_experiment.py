"""
sPAcP Upregulation Experiment
------------------------------
Uses calibrated PyDREAM parameter samples to simulate how increased sPAcP
synthesis capacity alters downstream AR signaling in LNCaP cells.

sPAcP (secreted PAcP) phosphorylates HER2, which is the opposite function
from cPAcP (which dephosphorylates HER2). Increasing sPAcP synthesis is
expected to increase HER2 phosphorylation and amplify downstream signaling,
in contrast to cPAcP upregulation which suppresses HER2 phosphorylation.

Four conditions per parameter tested:
  - Control (calibrated model, no change)
  - 2x, 3x, 4x, 5x fold-increase

Two parameters tested separately:
  - kcat_g_sPAcP_RNAp  (transcription rate)
  - k_terminate_sPAcP  (translation rate)

Observables: Her2_p_tot, cPAcP_tot, ERK_pp_tot, AR_p_tot, PSA_tot, CycD_tot
Time window:  10-day DHT stimulation
"""

import os
import sys
import csv as _csv
import numpy as np
import glob

HOME = os.path.expanduser('~')
sys.path.insert(0, os.path.join(HOME, 'TIBD_microenvironment'))

PYDREAM_DIR = os.path.join(HOME, 'Androgen-Receptor-Signaling', 'Tasseff_2010')
sys.path.insert(0, PYDREAM_DIR)

# Add observables BEFORE importing run_ar_signaling_pydream so the solver sees them
from AR_model import model
from pysb import Observable
AR   = model.monomers['AR']
ERK  = model.monomers['ERK']
CycD = model.monomers['CycD']
Observable('AR_p_tot',   AR(state='p'))
Observable('ERK_pp_tot', ERK(state='pp'))
Observable('CycD_tot',   CycD())

from run_ar_signaling_pydream import (expt_data_file, sim_protocols,
                                      custom_priors, no_sample, param_expts_map)
from param_calibration import ParameterCalibration

calibrator = ParameterCalibration(model,
                                  expt_data_file,
                                  sim_protocols,
                                  priors=custom_priors,
                                  no_sample=no_sample,
                                  param_expts_map=param_expts_map)

sample_files = sorted(glob.glob(os.path.join(PYDREAM_DIR,
                                             'dreamzs_5chain_sampled_params_chain_*.npy')))
print(f'Found {len(sample_files)} sampled_params files')

param_samples, log_ps = calibrator.plot_param_dist(
    sample_files,
    cutoff=2,
    show_plot=False,
    save_plot=False
)
print(f'Filtered posterior samples shape: {param_samples.shape}')

MAX_SAMPLES = 2000
if param_samples.shape[0] > MAX_SAMPLES:
    rng = np.random.default_rng(42)
    idx = rng.choice(param_samples.shape[0], size=MAX_SAMPLES, replace=False)
    param_samples = param_samples[idx]
    log_ps = log_ps[idx]
    print(f'Subsampled to {MAX_SAMPLES} posterior samples for simulation')

param_names = [calibrator.model.parameters[i].name
               for i in calibrator.parameter_idxs]

def get_col_idx(param_name):
    p_idx = param_names.index(param_name)
    return calibrator.samples_idxs[0][p_idx]

col_transcription = get_col_idx('kcat_g_sPAcP_RNAp')
col_translation   = get_col_idx('k_terminate_sPAcP')

print(f'kcat_g_sPAcP_RNAp  → column {col_transcription} in param_samples')
print(f'k_terminate_sPAcP  → column {col_translation}   in param_samples')

fold_changes = [2, 3, 4, 5]
n_base_cols  = param_samples.shape[1]
base_idxs    = list(calibrator.samples_idxs[0])

extra_cols = []
for fc in fold_changes:
    extra_cols.append((param_samples[:, col_transcription] + np.log10(fc)).reshape(-1, 1))
for fc in fold_changes:
    extra_cols.append((param_samples[:, col_translation]   + np.log10(fc)).reshape(-1, 1))

augmented_samples = np.hstack([param_samples] + extra_cols)
print(f'Augmented param_samples shape: {augmented_samples.shape}')

def make_shifted_idxs(base_idxs, original_col, new_col):
    idxs = list(base_idxs)
    idxs = [new_col if v == original_col else v for v in idxs]
    return idxs

# --- Transcription condition index lists ---
transcription_samples_idxs = [base_idxs]
transcription_labels        = ['control']
for j, fc in enumerate(fold_changes):
    new_col = n_base_cols + j
    transcription_samples_idxs.append(make_shifted_idxs(base_idxs, col_transcription, new_col))
    transcription_labels.append(f'{fc}x transcription')

# --- Translation condition index lists ---
translation_samples_idxs = [base_idxs]
translation_labels        = ['control']
for j, fc in enumerate(fold_changes):
    new_col = n_base_cols + len(fold_changes) + j
    translation_samples_idxs.append(make_shifted_idxs(base_idxs, col_translation, new_col))
    translation_labels.append(f'{fc}x translation')

tspan_days = np.linspace(0, 10 * 24 * 3600, 101)
observables = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']

SAVE_DIR = os.path.dirname(__file__)

n_t = len(transcription_samples_idxs)
n_l = len(translation_samples_idxs)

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

print('\n=== Running TRANSCRIPTION sPAcP upregulation simulations ===')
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
print('Transcription sPAcP upregulation simulations DONE')
_save_with_mean(
    sim_protocols[0], tspan_days, augmented_samples, calibrator.parameter_idxs,
    transcription_samples_idxs, observables,
    os.path.join(SAVE_DIR, 'SIM_DATA_transcription_sPAcP_upregulation')
)

print('\n=== Running TRANSLATION sPAcP upregulation simulations ===')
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
print('Translation sPAcP upregulation simulations DONE')
_save_with_mean(
    sim_protocols[0], tspan_days, augmented_samples, calibrator.parameter_idxs,
    translation_samples_idxs, observables,
    os.path.join(SAVE_DIR, 'SIM_DATA_translation_sPAcP_upregulation')
)

print('\nAll simulations complete. Plots saved to:', SAVE_DIR)
