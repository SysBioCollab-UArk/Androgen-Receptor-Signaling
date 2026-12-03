"""
DHT Castration Experiment
--------------------------
Simulates the effect of androgen deprivation by sweeping DHT from physiological
(10 nM) down to complete castration (0 nM) using the calibrated Tasseff AR model.

This models two clinical interventions:
  - Surgical castration (orchiectomy): testosterone removed, DHT drops to ~0 nM
  - Medical/chemical castration (LHRH agonists/antagonists): DHT suppressed to
    0.1-0.5 nM (residual adrenal androgen contribution remains)

Unlike the ADT experiment which adds a competitive AR antagonist at fixed DHT,
this experiment directly titrates the androgen ligand to show how the signaling
cascade responds to ligand-level deprivation.

DHT conditions tested (nM):
  - 10.0  Normal physiological (calibration baseline)
  -  5.0  Partial suppression
  -  1.0  Near-castrate
  -  0.5  Medical castration (LHRH agonist/antagonist range)
  -  0.1  Surgical castrate (residual adrenal androgens)
  -  0.0  Complete deprivation (zero androgens)

Observables: Her2_p_tot, cPAcP_tot, ERK_pp_tot, AR_p_tot, PSA_tot, CycD_tot
Time window:  10-day simulation (same as calibration)
Output:       SIM_DATA_castration.csv
"""

import os
import sys
import csv as _csv
import numpy as np
import glob

# ── 1. Point to Dr. Harris's utility modules ────────────────────────────────
HOME = os.path.expanduser('~')
sys.path.insert(0, os.path.join(HOME, 'PycharmProjects', 'TIBD_microenvironment'))

# ── 2. Point to the AR signaling model directory ────────────────────────────
#   AR_model.py and run_ar_signaling_pydream.py live here.
MODEL_DIR  = os.path.join(HOME, 'PycharmProjects', 'Androgen-Receptor-Signaling')
PYDREAM_DIR = os.path.join(MODEL_DIR, 'PyDREAM_Output')
sys.path.insert(0, MODEL_DIR)

# ── 3. Add observables BEFORE importing run_ar_signaling_pydream ─────────────
#   Python caches modules on first import. Adding observables here ensures the
#   solver created inside run_ar_signaling_pydream.py sees all 6 observables.
from AR_model import model
from pysb import Observable
AR_mon   = model.monomers['AR']
ERK_mon  = model.monomers['ERK']
CycD_mon = model.monomers['CycD']
Observable('AR_p_tot',   AR_mon(state='p'))
Observable('ERK_pp_tot', ERK_mon(state='pp'))
Observable('CycD_tot',   CycD_mon())

# ── 4. Import calibration infrastructure ────────────────────────────────────
from run_ar_signaling_pydream import (expt_data_file, sim_protocols,
                                      custom_priors, no_sample, param_expts_map,
                                      observables as obs_list)
from param_calibration import ParameterCalibration
from SIM_PROTOCOLS.sim_protocols import SequentialInjections, ScaleBkProtocol
from pysb.simulator import ScipyOdeSimulator

calibrator = ParameterCalibration(model,
                                  expt_data_file,
                                  sim_protocols,
                                  priors=custom_priors,
                                  no_sample=no_sample,
                                  param_expts_map=param_expts_map)

# ── 5. Load and filter posterior samples ─────────────────────────────────────
#   - Burn-in: first 50% of iterations discarded per chain
#   - Quality filter: samples with log-likelihood < mean - 2*std removed
sample_files = sorted(glob.glob(
    os.path.join(PYDREAM_DIR, 'dreamzs_5chain_sampled_params_chain_*.npy')))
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
    log_ps        = log_ps[idx]
    print(f'Subsampled to {MAX_SAMPLES} posterior samples for simulation')

base_idxs = list(calibrator.samples_idxs[0])

# ── 6. Build one simulation protocol per DHT dose ───────────────────────────
#   Each protocol equilibrates the model for 10 days, then at t=0 injects
#   the specified amount of DHT. Zero DHT simulates complete castration.
#   expt_data is taken from the calibration protocol so ScaleBkProtocol can
#   normalise on the same scale used during parameter inference.
t_equil = 10 * 24 * 3600          # 10-day equilibration in seconds

DHT_doses_nM = [10.0, 5.0, 1.0, 0.5, 0.1, 0.0]
dose_labels  = [
    '10.0 nM DHT (physiological)',
    ' 5.0 nM DHT (50% reduction)',
    ' 1.0 nM DHT (90% reduction)',
    ' 0.5 nM DHT (medical castration)',
    ' 0.1 nM DHT (surgical castrate)',
    ' 0.0 nM DHT (complete deprivation)',
]

expt_data = sim_protocols[0].expt_data
solver    = ScipyOdeSimulator(model)

castration_protocols = []
for dose in DHT_doses_nM:
    inj = SequentialInjections(
        solver,
        t_equil=t_equil,
        adapt_equil=True,  # matches the equilibration used during calibration
        time_perturb_value={0: [('DHT(b=None)', dose)]}
    )
    castration_protocols.append(
        ScaleBkProtocol(inj, obs_list, expt_data=expt_data))

# ── 7. Run simulations and save results ──────────────────────────────────────
tspan_days = np.linspace(0, 10 * 24 * 3600, 101)
observables = ['Her2_p_tot', 'cPAcP_tot', 'ERK_pp_tot', 'AR_p_tot', 'PSA_tot', 'CycD_tot']
SAVE_DIR    = os.path.dirname(os.path.abspath(__file__))
n_cond      = len(castration_protocols)


def _save_with_mean(protocols, tspan, samples, parameter_idxs,
                    samples_idxs_list, observables, save_path):
    """Run each condition, compute 5th/95th percentile and mean, write CSV."""
    base_pv = np.array([p.value for p in model.parameters])
    if not isinstance(protocols, list):
        protocols = [protocols] * len(samples_idxs_list)
    rows = []
    for sim_id, (protocol, idxs) in enumerate(zip(protocols, samples_idxs_list)):
        print(f'\n  Condition {sim_id + 1}/{len(samples_idxs_list)}: {dose_labels[sim_id]}')
        yvals_dict = {obs: [] for obs in observables}
        n_removed  = 0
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
                print(f'    {i + 1}', end=' ', flush=True)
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
    print(f'\nSaved: {save_path}.csv')


print('\n=== Running castration simulations ===')
calibrator.plot_timecourses(
    model,
    tspans         = [tspan_days] * n_cond,
    sim_protocols  = castration_protocols,
    param_samples  = param_samples,
    parameter_idxs = calibrator.parameter_idxs,
    observables    = [observables] * n_cond,
    samples_idxs   = [base_idxs] * n_cond,
    exp_data       = None,
    show_plot      = False,
    save_plot      = SAVE_DIR,
    separate_plots = False,
    xlabel         = 'time (days)',
    ylabels        = [['amount (relative)'] * len(observables)] * n_cond,
    leg_labels     = [[label] * len(observables) for label in dose_labels],
    save_sim_data  = False
)
print('plot_timecourses pass DONE')

_save_with_mean(
    castration_protocols,
    tspan_days,
    param_samples,
    calibrator.parameter_idxs,
    [base_idxs] * n_cond,
    observables,
    os.path.join(SAVE_DIR, 'SIM_DATA_castration')
)

print('\nAll simulations complete. Output saved to:', SAVE_DIR)
