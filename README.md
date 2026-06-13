# Accelerated Connectomic DBS Programming via Dual-Level Bayesian Optimization

Patient-specific optimization of deep brain stimulation (DBS) parameters for
treatment-resistant depression with 8-contact leads, combining an accelerated
[Lead-DBS](https://www.lead-dbs.org/) evaluation pipeline with a dual-level
Bayesian optimization (BO) strategy.

This repository contains the **original optimization code** accompanying the paper:

> L. Li, F. Wang, B. Zhou, Y. Lai, A. H. Khandoker, B. Sun, and M. L. Seghier,
> "Personalized Deep Brain Stimulation Programming for Treatment-Resistant
> Depression: A Dual-Level Bayesian Optimization Framework,"
> *IEEE Transactions on Neural Systems and Rehabilitation Engineering* (under review).
>
> A preliminary version appeared as:
> L. Li *et al.*, "Fast Patient-Specific Optimization of Deep Brain Stimulation
> Parameters for Treatment-Resistant Depression with 8-Contact Leads,"
> *Proc. 48th Annu. Int. Conf. IEEE EMBC*, 2026.

## What this is

The framework searches the bilateral 8-contact stimulation space
(92 × 92 = 8,464 asymmetric contact pairs) and refines stimulation amplitude:

- **BO-1** — discrete contact-pair screening over the 8,464-pair space.
- **BO-2** — continuous amplitude refinement for the top-ranked pairs.
- **Acceleration layer** — KD-tree reuse, range-search caching, and memory-aware
  field resolution that reduce per-evaluation latency relative to a naive
  Lead-DBS evaluation loop.

Each candidate setting is scored by the spatial correlation between its
stimulation-induced connectivity fingerprint and a treatment-response reference
map (`R_ref`).

## Repository layout

```
src/
  bo1_contact_screening.m       BO-1: discrete contact-pair screening (8,464 pairs)
  bo2_amplitude_refinement.m    BO-2: amplitude refinement over the top-ranked pairs
  dbs_optimization.m            core per-configuration optimization routine
  main_horn.m                   evaluator entry point (objective for the BO loop)
  rangesearch_fast.m            spatial range-search acceleration
  KDTreeSearcher_mex.m          KD-tree spatial-index reuse
  resolveVATSeeds_fast.m        accelerated VTA seed resolution
  getSpatialCorrelation.m       connectivity-alignment scoring
  buildElspec.m, k_struct_init.m   electrode / problem setup
  EarlyStopState.m, appendLog.m    early-stopping and logging
  showProfileSummary.m, dataProcess.m   profiling / post-processing
```

## Requirements

- **MATLAB** R2022b or later, with the Statistics and Machine Learning Toolbox
  (`bayesopt`) and the Parallel Computing Toolbox (`parfor`).
- **[Lead-DBS](https://www.lead-dbs.org/) v3.0** — required at runtime. This
  repository contains only the optimization layer; it calls into the Lead-DBS
  electric-field / VTA machinery, which must be installed separately. A small
  number of Lead-DBS functions were modified for acceleration; those patches are
  available on request and are not redistributed here to respect the Lead-DBS
  license.
- **Normative connectome** — the [HCP](https://www.humanconnectomeproject.org/)
  normative structural connectome, obtained separately through the Human
  Connectome Project. It is not redistributed here.

## Dependencies not included in this repository

This repository provides the original optimization layer. To keep the release
free of third-party code, machine-specific configuration, and large binaries,
the following runtime dependencies are **not** bundled and are available on
request:

- `getoptslocal_mapper` — builds the Lead-DBS `options` struct for the local
  installation (called by `main_horn.m`). Excluded because it embeds
  machine-specific paths; a sanitized version is available on request.
- `cs_dmri_conseed_map_new` — connectome seed-to-map routine (called by
  `dbs_optimization.m`), a modified Lead-DBS function not redistributed here to
  respect the Lead-DBS license.
- Compiled MEX accelerators — `kdtree_builder` (used by `KDTreeSearcher_mex.m`)
  and the KD-tree `knnsearchmex` path (used by `rangesearch_fast.m`). These are
  platform-specific binaries; build them from the corresponding sources or
  request the prebuilt versions.

In short: the scripts here document the algorithm and the acceleration strategy;
running them end-to-end additionally requires a Lead-DBS v3.0 installation, the
helpers above, and a patient Lead-DBS reconstruction.

## Usage

Set the patient Lead-DBS derivatives path and subject ID at the top of the
entry script, then run:

```matlab
% set the patient folder and Lead-DBS derivatives root at the top of each script
patientID    = 'demo_subject';            % your Lead-DBS subject folder
leaddbs_path = './derivatives/leaddbs/';  % your Lead-DBS derivatives root

bo1_contact_screening      % BO-1: screen the 8,464 contact pairs -> Top-K shortlist
bo2_amplitude_refinement   % BO-2: refine amplitude over the shortlist
```

The scripts use placeholder paths and a `demo_subject` identifier; substitute
your own Lead-DBS reconstruction. Patient imaging data are **not** included for
privacy reasons.

Expected inputs (generated from your own Lead-DBS subject, not bundled):

- a Lead-DBS reconstruction under `<leaddbs_path>/sub-<patientID>/reconstruction/`;
- `all_combinations_92x92_final.xlsx` — the enumerated bilateral contact
  configurations (BO-1 input);
- `Out.mat` — per-configuration scoring outputs;
- `Top20_*.mat` — the BO-1 shortlist consumed by BO-2.

## Data availability

Patient imaging data cannot be shared due to privacy regulations. The HCP
normative connectome is publicly available through the Human Connectome Project.
This repository provides the optimization source code; derived per-configuration
scores and convergence logs are available on request.

## License

[GPL-3.0](LICENSE), for compatibility with the Lead-DBS toolbox on which this
code depends at runtime.
