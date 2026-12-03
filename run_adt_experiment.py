"""
ADT (Androgen Deprivation Therapy) Simulation Experiment
----------------------------------------------------------
Simulates the effect of an AR inhibitor (ARi) that competes with DHT for binding at the AR ligand site. ARi represents
enzalutamide-class competitive AR antagonists used in clinical ADT.

ARi is added to the model as a new monomer in this script without modifying AR_model.py. It binds competitively at the
AR lig site, preventing DHT binding and AR activation.

Conditions tested (ARi concentration at t=0, alongside 10 nM DHT):
  - Control: 0 nM ARi (no treatment)
  - 2.5 nM ARi
  - 5 nM ARi
  - 10 nM ARi  (1:1 equimolar with DHT)
  - 50 nM ARi
  - 100 nM ARi

Observables: Her2_p_tot, cPAcP_tot, ERK_pp_tot, AR_p_tot, PSA_tot, CycD_tot
Time window:  10-day DHT stimulation
"""
import os
import sys

THIS_DIR = os.path.dirname(__file__)
PYDREAM_DIR = os.path.join(THIS_DIR, 'PyDREAM_Output')
sys.path.insert(0, PYDREAM_DIR)

from run_ar_signaling_pydream import *
from pysb import Observable, Monomer, Parameter, Rule, Initial
from pysb.util import alias_model_components
import numpy as np

### APPROACH ###
# Phase 1: Recreate the `ParameterCalibration` object from the `run_ar_signaling_pydream` script used to generate the
#          PyDREAM parameter samples. Then, load the parameter samples using `plot_pydream_output()` with
#          `which_plots=2`. This indicates that only the log-likelihood and posterior distribution plots should be
#          generated. In doing so, parameter values during the burn-in period and that fall below the specified
#          log-likelihood threshold are discarded. The function returns the filtered parameter values, which we can then
#          use to run perturbation experiments in Phase 2.
# Phase 2: Add new Observables, Monomers, Parameters, Initials and Rules to the imported model object from
#          `run_ar_signaling_pydream`. After doing this, need to call `model.reset_equations()` to regenerate the full
#          lists of species and reactions, which is necessary for running the perturbation simulations. Create new
#          `ScaleBkProtocol` simulation protocol objects, add new observables to the `observables` list if desired, and
#          run the simulations using `ParameterCalibration.plot_timecourses()`. Make sure to save the simulation data by
#          setting `save_sim_data` to True or as a string, which can include the directory path. We can use the data in
#          the generated `SIM_DATA.csv` file to generate better looking figures later.

# ── 1. Recreate the calibrator from `run_ar_signaling_pydream`
calibrator = ParameterCalibration(model,
                                  expt_data_file,
                                  sim_protocols=sim_protocols,
                                  priors=custom_priors,
                                  no_sample=no_sample,
                                  param_expts_map=param_expts_map)

# ── 2. Load and filter parameter samples
kwargs = {'show_plots': True,
          'plot_ll_args': {'cutoff': 2, 'fontsizes': {'labels': 14, 'ticks': 14, 'legend': 14}, 'leg_ncols': 2},
          'plot_pd_args': {'sharex': 'all', 'fontsize': 28, 'labelsize': 24, 'bw_adjust': 3, 'plot_priors': True},
          'plot_tc_args': {'separate_plots': False, 'save_sim_data': True},
          'which_plots': 2}

max_iter = None  # 50000  # Set this to `None` to use all the PyDREAM samples
_, (param_samples, _, _, _), _ = plot_pydream_output(PYDREAM_DIR, calibrator, max_iter=max_iter, **kwargs)

# ── 3. Add observables to model imported from `run_ar_signaling_pydream`
alias_model_components()

Observable('AR_p_tot',   AR(state='p'))
Observable('ERK_pp_tot', ERK(state='pp'))
Observable('CycD_tot',   CycD())

# ── 4. Add ARi monomer and competitive binding rules to the model.
#       ARi binds at the AR lig site (same site as DHT), preventing DHT binding. Binding/unbinding rate constants are
#       set to values for DHT binding/unbinding, as a baseline assumption.
#       Components are defined at module scope (same pattern as Observable additions), so PySB's SelfExporter
#       automatically attaches them to the active model.
Monomer('ARi', ['b'])
Parameter('ARi_0', 0)  # start at zero; injected via protocol
# Parameter('kf_AR_binds_ARi', 2.486)     # same as kf_AR_binds_DHT (baseline assumption)
# Parameter('kr_AR_binds_ARi', 5.42e-5)   # same as kr_AR_binds_DHT (baseline assumption)

alias_model_components()

# The site constraints here mirror `AR_binds_DHT` in AR_model.py exactly, so ARi competes with DHT for the same
# AR population: unliganded, un-dimerized (ar=None), not bound to ERK or Pase5, not bound to DNA (gene=None), and
# unphosphorylated (state='u'). Without these constraints the pattern matches AR in any context, which lets ARi
# bind and unbind phosphorylated, dimerized and DNA-bound AR (29 ARi species instead of 2).
# There is deliberately no `AR_phos_ARi` counterpart to `AR_phos_DHT`: ARi occupies the ligand site without
# triggering AR activation, which is what makes it an antagonist rather than an agonist.
Rule('AR_binds_ARi',
     AR(lig=None, ar=None, erk=None, pase5=None, gene=None, state='u') + ARi(b=None) |
     AR(lig=1, ar=None, erk=None, pase5=None, gene=None, state='u') % ARi(b=1),
     kf_AR_binds_DHT, kr_AR_binds_DHT)

Initial(ARi(b=None), ARi_0)

# ── 5. Build simulation protocols for each ARi dose.
#       Each condition uses the same calibrated parameters but a different ARi injection amount at t=0 alongside the
#       standard 10 nM DHT. `expt_data` is imported from `run_ar_signaling_pydream`.
ARi_doses_nM = [0, 2.5, 5, 10, 50, 100]
condition_labels = [f'{d} nM ARi' if d > 0 else 'control (0 nM ARi)' for d in ARi_doses_nM]

t_equil = 10 * 24 * 3600  # 10 days
model.reset_equations()  # clear out model.species, model.reactions, etc.
solver = ScipyOdeSimulator(model)

# `adapt_equil=True` matches the calibration protocol in `run_ar_signaling_pydream`, so the simulations here
# equilibrate the same way as the simulations the parameter samples were fit with.
# NOTE: `warm_start` is not set. Adding the ARi monomer changes the species list (211 -> 213), and
# `ConservationWarmStart.from_file()` verifies the saved species ordering against the model, so AR_warm_start.npz
# is rejected here by design. Using a warm start in this script would require an npz generated for the
# ARi-extended model.
adt_protocols = []
for dose in ARi_doses_nM:
    inj = SequentialInjections(solver, t_equil=t_equil, adapt_equil=True,
                               time_perturb_value={0: [('DHT(b=None)', 10), ('ARi(b=None)', dose)]})
    adt_protocols.append(ScaleBkProtocol(inj, observables, expt_data=expt_data))
n_cond = len(adt_protocols)

# ── 6. Run simulations
tspan_days = np.linspace(0, 10 * 24 * 3600, 101)
tspan_days = np.unique(np.append(tspan_days, expt_data['time'].unique()))
# expand the observables list
observables += ['ERK_pp_tot', 'AR_p_tot', 'CycD_tot']  # First three are ['Her2_p_tot', 'cPAcP_tot', 'PSA_tot']

ParameterCalibration.plot_timecourses(
    model,
    tspans         = [tspan_days] * n_cond,
    sim_protocols  = adt_protocols,
    param_samples  = param_samples,
    parameter_idxs = calibrator.parameter_idxs,
    observables    = [observables] * n_cond,
    samples_idxs   = [calibrator.samples_idxs[0]] * n_cond,
    exp_data       = calibrator.raw_data,
    show_plot      = True,
    save_plot      = PYDREAM_DIR,
    separate_plots = False,
    xlabel         = 'time (s)',
    ylabels        = [['amount'] * len(observables)] * n_cond,
    leg_labels     = [[label] * len(observables) for label in condition_labels],
    save_sim_data  = os.path.join(PYDREAM_DIR, 'SIM_DATA'),
    num_tc         = 10000  # None  # Set to an integer (e.g., 10) to limit the number of simulations to run
)
