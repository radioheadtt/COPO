# COPO reproducibility code

This bundle contains the numerical code for the main text, supplementary
material, and response letter. Explanations, experiment descriptions, data
instructions, and attribution are collected in this README. The executable
files contain the algorithms, explicit settings, and a small job runner.
The older deployment bundles and completed server runs are preserved separately.

## Requirements

Use Python 3.10+ and R 4.3.1. `config/packages.csv` lists the recorded R package
versions; compiled numerical libraries and platform differences can change
floating-point results and timings. Single-cell IF-PCA needs MATLAB and the
pinned authors' source. CHIME for the reported single-cell pairs uses the
accelerated quadratic implementation, its unchanged tuning grid, and its
explicit stabilization; the pinned Dantzig adapter is retained for studies
that used it. Do not interpret the two as the same implementation.

## Running the experiments

Extract the archive and enter its directory:

```bash
tar -xzf COPO-reproducibility-2026-12-07.tar.gz
cd COPO-reproducibility
```

With Python and R available, install the pinned dependencies and obtain the
external baseline sources:

```bash
export R_LIBS_USER="$PWD/.Rlib"
mkdir -p "$R_LIBS_USER"
Rscript install.R
python3 scripts/fetch_baselines.py --dest third_party
```

Prepare and run all reported numerical families:

```bash
python3 run.py prepare --run-dir runs/full \
  --cell-data /path/to/cell_types.rds \
  --ifpca-source "$PWD/third_party/ifpca/ifpca.m" \
  --chime-source "$PWD/third_party/chime" \
  --matlab-command /path/to/matlab
python3 run.py run --run-dir runs/full --workers 1
```

Omitting `--studies` selects all reported numerical families, including the
paired log-determinant ablation, R3C5, the larger-K extension, and the repeated
cap-1000 single-cell comparison. Use `python3 run.py list` to inspect their
settings and repetition counts. Increase `--workers` to run independent
batches in parallel, according to the available memory. Each batch writes
its console output to `logs/batch-NNNNN.log`.

For a short synthetic pipeline check:

```bash
python3 run.py prepare --profile smoke --studies spherical-sd \
  --run-dir runs/check --allow-missing-baselines
python3 run.py run --run-dir runs/check --workers 1
```

The smoke profile is a small fixture, not a reproduction of the reported
experiment. To select particular families, supply comma-separated IDs through
`--studies`. Missing external baselines remain explicit when
`--allow-missing-baselines` is specified. Existing checkpoints are skipped after
checking their stored task identity. To resume interrupted work, run the same
`run` command after the previous process has stopped. Use a new run directory
after changing settings or code; the saved source checksums prevent mixing
implementations. Collection runs after all required batches finish.

## Results

Each run contains `tasks.csv`, `config.json`, per-task `checkpoints/*.rds`, and
batch logs. Collection produces `tables/results.csv`, `tables/dataset_metrics.csv`,
`tables/summary.csv`, iteration/selection summaries, and PDF/PNG files in
`plots/`. Errors, unavailable baselines, and nonconverged fits remain explicit.
Dataset-level averaging precedes Monte Carlo intervals; initialization repeats
are not independent datasets. Single-run cap comparisons have no repetition-based
intervals. Error means condition on returned partitions, with completion rates
reported separately. Timings include numerical work and vary by machine.

Run `python3 run.py collect --run-dir runs/full`
to regenerate tables and figures from saved fits without refitting. The plotting
functions preserve the shared method colors and Helvetica/Cairo publication
style. The plots reproduce the numerical comparisons; page placement and panel
assembly in LaTeX are separate from fitting.

The optional uncentered comparisons are selected explicitly with
`--studies single-cell-first100-uncentered,single-cell-response-uncentered`.
Their seeds match the corresponding centered studies. They omit only feature
mean subtraction; other methods retain intrinsic transformations such as
IF-PCA standardization. These optional runs do not replace the reported centered
results. The expanded cap sweep uses one run per setting, while
`single-cell-repeated` reproduces the 20-run cap-1000 table separately.

## External data and baseline sources

The prepared single-cell object has 18,315 cells and 19,298 activity-count
features, with MD5 `70217072f9c4014968451300c67d59af`. Supply it using `--cell-data`.
It is not redistributed. The manuscript identifies the [CELLxGENE collection](https://cellxgene.cziscience.com/collections/d36ca85c-3e8b-444c-ba3e-a645040c6185), but the exact conversion to the archived object has not been recovered. Obtain the checksum-matching prepared object from the authors to reproduce the original selection; a fresh collection download has not been verified as equivalent. A portable count list with `counts`, `cell_type`, and the canonical `source_md5` is also accepted when its own file checksum is supplied through `--single-cell-md5`. Do not substitute a different biological dataset. The counts are normalized to a per-cell total of 100,
log1p-transformed, and feature-centered within each selected dataset.

`fetch_baselines.py` downloads the pinned IF-PCA and original CHIME dependencies
and verifies their checksums. Authors' source terms remain applicable; these
external MATLAB files are not included in this archive. The CHIME paper-quadratic
code is the original MIT implementation supplied with this project. Its strict
zero-ridge and explicitly stabilized tuning results are stored separately;
the stabilized result is used in the reported single-cell comparison. No cell-type
labels enter its tuning. MATLAB is invoked with one computational thread.

## Coverage and limitations

The catalog retains numerical constants, method controls, distribution laws,
seeds, and repetition counts. The larger-K settings are included in the same
Gaussian family. The log-determinant stability comparison has its own script
and supplied synthetic embedding/initialization fixture, so its paired refinement
trajectories can be reproduced exactly without biological data or rerunning
an unrelated simulation. Its README section below identifies the fixture and
explains its origin. Full reruns reproduce statistical experiments; floating-point
identity across systems is not guaranteed. Existing numbers are never substituted
for a missing or failed new fit.


## Experiment specifications

### Experiment coverage and scientific settings

This release generates **new results for COPO with a full log-determinant term
and fixed equal mixing proportions**. It does not replay historical
quadratic-distance results or claim that those numbers were produced by the
modified rule. The versioned scientific specification is
`config/studies.json`; the coverage table below maps the studies to the current
paper, supplement and response assets. Source fingerprints and the origin of
each data-generating law are described below.
No old fitted result, private checkpoint tree or old experiment directory is a
runtime input.

## Reported studies

| Study ID | Data and settings | Replications and original refinement budget |
|---|---|---|
| `paper-boundaries` | Two Gaussian examples: n=500, p=2000, balanced. Elliptical example has alpha 10/6 and component SDs (3,1)/(5,2) across coordinate halves. Hyperbolic example has alpha 5/3 and SDs (2,1)/(1,3). | One illustrated dataset per example; source generation seeds 1/2; three displayed updates. |
| `figure2-highdim-original` (R3C5) | Original four non-Gaussian laws and native J grid, plus Ising/Gamma/negative-binomial p=500,2500,5000,12500,25000 and probit p=1008,2004,5004,10008, extending p/n to about 50. | 51 cells × 200 datasets; K-means, SVD spectral, DD spectral and logdet COPO; floor(log n) updates. Included by default; Full reproductions are generated by this bundle. |
| `sparse-centers` | n=100. Support panel: p=500, total contrast support 20,60,100,140,180, alpha 4. Dimension panel: p=200,400,600,800,1000, support 2floor(.1p/2), alpha 4(p/n)^(1/4). Isotropic Gaussian noise. | 200 per cell; floor(log n) updates. |
| `gaussian-em` | n=500, p=40,80,120,160,200,500,1000,1500,2000,5000. Mean entries 10/sqrt(p) in opposite coordinate halves; component half-SDs (5,1)/(1,5). | 200 per cell; floor(log n) updates. Ambient EM retains the source restriction p<n/2. |
| `snr-phase` | n=100, p=1000, balanced. A 20×20 grid x, y in [.05,1.5] calibrates center separation and orthogonal noise variance. | 200 per cell; four-update primary result and until-stable diagnostic capped at 50. |
| `cluster-selection` | Gaussian regular-simplex means, K0=3,4,5, n=200,400,800,1600, p=n/2. Rank K0−1, minimum separation 3sqrt(log(n)/log300). | 200 per cell; no COPO. Candidate k=1:8,30 K-means++/Lloyd starts, max 300; baseline c=.25, sensitivities .20/.30. |
| `snr-geometry` | Analytic quadratic-reference geometry used to define SNR. | No Monte Carlo task. The illustration does not identify the exact finite-logdet boundary. |
| `variance-rp` | n=100, p=5000, K=2, balanced. Delta 4,6,8,10,12; component SD ratios 1,3,4. Spherical covariances have weighted mean I. RP dimension 7; ensemble 30, trim fraction .1. | 100 per cell; four COPO updates. The current two-panel figure uses ratios 1/3; ratio 4 remains an explicit canonical setting. |
| `weak-fixed-p` | p=1000, n=100,200,400,800,1600,3200,6400. Variances .4/1.6. Separation solves the finite-n reference-SNR equation SNR=2sqrt(loglog n). | 200 per cell; floor(log n) updates. Calibration uses the same quadratic-reference SNR as the theory; it is not retuned using observed performance. |
| `spherical-sd` | n=100, p=1000, Delta 6/8; component SD ratios r=1:6. Covariances 2r²/(1+r²)I and 2/(1+r²)I. | 200 per cell; four updates. Both separations are regenerated together; archived Delta 8 records are not combined with new Delta 6 records. |
| `kernel-circles` | n=400, two circles of radii .25/1; coordinate noise SD .20,.25,.30,.40,.50,.60. Gaussian RBF bandwidth .15×median pairwise distance, shared by all methods. | 50 per cell; floor(log n) updates. The fixed assignment illustration uses noise .25. |
| `gaussian-robustness` | Explicit 141-row Gaussian robustness design, including the K=2,...,8 extension: n=800, p=200/2000, larger/misspecified K and signal/covariance controls. | 100 per row; floor(log n) updates. K_true, K_fit and embedding_rank remain separate fields. |
| `unequal-sizes` | n=800, p=2000, K=2, Delta 12; minority proportions .1,.2,.3,.4,.5. Isotropic controls and trace-normalized component-specific spikes h=16, eta=1. | 100 per cell; six updates. The current imbalance figure uses the h=16, eta=1 cells. |
| `single-cell-first100` | First 100 source cells of each of five annotated types; one joint n=500 case and all ten n=200 pairs; p=19298. | One prescribed optimizer seed per case/method; six joint/five pair COPO updates. |
| `single-cell-response` | Per-type caps 100,200,300,400,500,1000,1500,2000,3000,5000, plus all 18315 cells (Full); p=19298, K=5, rank 5. | One paired sampling/optimizer run per cap and one fit on the fixed full dataset; no repetition-based intervals. COPO floor(log n) updates, nine for full data. HDDC is requested for caps, not full data. |
| `initialization` | n=200, p=2000, Delta 4/8, isotropic/opposite-shape/unequal-volume covariance. Oracle corruption 0,.05,.1,.2,.3,.4,.5 plus the active Delta 4 opposite-shape DD20 stability study. | 100 datasets; five oracle corruptions per cell or ten practical DD20 seeds per dataset. COPO fixed five updates and stable variants; hard QDA, hard EM and soft EM comparators. |

All method lists are explicit in the catalog. Settings may override a study's
method list, as in the full-data single-cell row. `control.method_controls`
records the distinct fixed/stable budgets and prior conventions of the
initialization comparators. Thus one method's stopping rule is not silently
applied to every method in that study.

## Data laws and geometry

For the Gaussian robustness families, the K component means are
Delta/sqrt(2) times orthonormal columns of a seeded dense Gaussian QR basis.
The spike model is p/(p+h−1)[I+(h−1)u_k u_k^T], with directions determined by
the canonical eta parameter. The volume model normalizes the covariance
weighted by the actual component proportions to I. The spherical SD study is
the balanced special case. The initialization studies instead retain the
original deterministic coordinate-half mean basis; their opposite-shape
covariances have half-variances (1.8,.2)/(.2,1.8), and unequal-volume covariances
are 1.8I/.2I. These configurations are deliberately separate.

The original Figure2 Ising observations are 0/1 spins in four-variable blocks.
They use the original IsingSampler MH calls, default 100 iterations, beta 1:
positive off-diagonal .1^distance with fields (-1,-1,-1,-1), and negative
.3^distance with fields (-3,-3,-1,-1). An exact equilibrium sampler is not
substituted. Probit retains independent Gaussian pairs with component/block
correlations Uniform[0,.5], thresholds (1,.1) versus (1.5,−.2) across the two
halves, and the original preceding-column/zero-index 3J encoding. Independent
pairs are sampled directly instead of diagonalizing a large covariance; the
law is the same, while random-stream consumption differs from the old dense
implementation. Gamma and negative-binomial parameters are unchanged.

The phase generator retains noise variance 1 in the mean plane and variance v
in its orthogonal complement. With L=2log n, it uses Delta=2sqrt(L/x),
tr(Sigma²)=nLy/[(1−1/n)x²], and v=sqrt((tr(Sigma²)−2)/(p−2)). The resulting
quadratic-reference SNR²=L/(x+y). This scalar identity is specific to this
model; it is not imposed on arbitrary mixtures.

Kernel methods receive the RBF matrix as a **Gram matrix**, not as a new
feature matrix. The original points, realized bandwidth and kernel are saved
with the dataset. All four kernel methods use the same kernel. The normalized
spectral baseline hollows the affinity, normalizes degrees, and normalizes rows
of the leading eigenvectors before K-means.

## Single-cell input and preprocessing

The external biological input is identified by the canonical prepared RDS
MD5 `70217072f9c4014968451300c67d59af`. It contains 18315 cells, 19298 features,
and type counts 156 endothelial, 165 smooth muscle, 15607 stromal, 2104 pericytes,
and 283 leukocytes. `data.single_cell` is the input path. A portable list RDS
with fields `counts` (features×cells),`cell_type` and `source_md5` is also accepted
when its own exact file digest is supplied as `data.single_cell_md5`; its
`source_md5` must identify the canonical prepared source. Dimensions, type
counts and nonnegative integer counts are validated before analysis. See the
release data guide for preparation and external access.

Every selected joint, pair, capped or full-data case is processed independently:
normalize each cell's total activity to 100, apply log1p entrywise, and subtract
each feature's mean over the **current selected cells**. Retain every feature
without variance scaling. Large centered matrices are represented by a sparse
log-count matrix and a feature-mean vector, rather than materialized densely.
Class-capped samples use shared within-class orderings within each replicate,
so smaller caps are nested in larger caps. Full-data optimizer repetitions use
fixed observations and the prescribed fixed embedding seed; they are not
biological replications.

The current main-paper IF-PCA column uses the authors' released MATLAB
implementation. It differs from the older R helper in four pairs. Consequently,
reproducing the older plotting script alone does not reproduce the current
main table. Official IF-PCA and CHIME implementations are external inputs to
this release; none is silently replaced by an implementation with the same name.
CHIME applies to two-component cases only. Missing baselines and failed fits
must remain explicit in collection; they are not assigned zero error.

## Additional catalog entries

`--suite all` additionally includes the new `spherical-iterations` diagnostic
and two explicitly supporting studies:

- `spherical-iterations`:n=200, p=2000, SD ratio 3, Delta 6/7; 100 datasets and ten
  oracle 20%-corrupted or DD20 initializations each; stable logdet COPO capped at 200.
- `gaussian-highdim`:n=100, p=1000,2000,3000,4000,5000, Delta 4,6,8,10,12; isotropic,
  common-spike, different-spike and SD 2 volume controls; 100 cells×100 datasets.
- `r3-nongaussian-support`:n=200, p=200,1000,2000,5000,10000; Delta 4,8,12; bounded
  or centered Gamma noise with independent four-coordinate correlation blocks
  rho .3; equal or unequal-volume covariance; 60 cells×200 datasets.

Older moons/covariance-only kernel explorations, raw-count single-cell studies,
scale searches, and obsolete figure versions are not active reported studies
and are not silently included in this release's default experiment budget.
The catalog does not claim to collect every exploratory file in the author's
working archive. No alternate moon generator is labeled as sklearn.make_moons.

## Profiles, seeds and uncertainty

`full` uses the listed scientific dimensions, settings, methods and repetitions.
`pilot` uses two repetitions at first, middle and last listed settings. It does
not change those settings. `smoke` uses one explicitly labeled small fixture:
n=40, p=80 for ordinary simulation families. Probit uses 26 latent variables and 78
encoded columns to preserve complete 3J coding and latent pairs; circles remain
intrinsically 2D. Single-cell smoke input is a labeled synthetic count fixture,
not an example drawn from the biological data. Smoke output cannot be reported
as a full or biological experiment.

The requested task seed and actual generation seed are recorded separately.
The two boundary examples retain their source seeds 1/2. All other experiments
use the new run namespace. Reusing a source seed is not a claim of bitwise
historical sample recovery. Canonical data laws are preserved; the implementation
avoids obsolete workspace state and unnecessary dense decompositions.

Shared-data studies record their pairing group explicitly. Initializer seeds
are nested within each independent dataset; uncertainty must first average over
those seeds before comparing independent datasets. Iteration curves retain
current/last-available partitions and all failures; carrying a stopped partition
forward is a diagnostic convention, not an additional update. Fixed-budget
completion is distinct from unchanged-label convergence. No favorable seed,
intermediate iteration or successful subset replaces the prespecified result.

Historical gaps are retained as provenance facts: the original Figure2 prose
and generators disagreed on n/Ising coding; some negative-binomial records were
missing; legacy boundary captions disagreed on p; and the old Gaussian/EM table
mixed error and runtime columns. This fresh release uses explicit generator
settings and named numerical fields rather than claiming to repair historical
records retroactively.


## Numerical implementation

# Shared numerical API

Source `R/copo.R`, `R/embedding.R`, then `R/baselines.R`. Every COPO method,
including canonical-SVD and kernel variants, calls `copo_fit`. No historical
quadratic-only fitter is imported.

The algorithm ID is `copo-logdet-equal-priors-v1`. Given fixed coordinates,
component means and covariances are maximum-likelihood estimates (covariance
denominator equals current component size). Assignment minimizes

```
(u - mean_k)' inverse(cov_k) (u - mean_k) + log(det(cov_k))
```

The determinant is the full natural logarithm. Priors remain fixed and equal;
there is no mixture-weight term, ridge, pseudodeterminant, empty-component
rescue, or fallback to the old cost. Exact score ties choose the first label.
The default inverse is Cholesky. `inverse="pinv"` is an explicitly recorded
diagnostic using the requested eigenvalue cutoff; it still requires a full
positive-definite covariance for the determinant. Truncating a positive small
eigenvalue can change the assignment and its affine invariance, so this option
is distinct from the default full-inverse method.
The historical control name `inverse="solve"` is accepted as an alias for the
same full ordinary inverse evaluated by Cholesky; `requested_inverse` records
that alias separately from the backend actually used.

`K` and the number of embedding columns can differ. The fixed mode performs the
prescribed updates (default `floor(log(n))`, at least one) and records a separate
next-update diagnostic without replacing the returned labels. A partition that
becomes singular on the final fixed update is retained as a completed fixed
computation, with failed final covariance diagnostics. Stable mode stops at
unchanged labels, a repeated partition, a numerical failure, or 200 updates.
Fixed completion is not a convergence claim. Failed fits return `cluster=NULL`,
the last labels, the failed attempted-update number, and all completed history
states. Until-stable cap/cycle fits have `status="nonconverged"`.

## Embeddings and centering

`copo_embedding(X, rank, type, seed)` accepts a dense or Matrix sparse matrix,
or `list(matrix=X, center=feature_means)` to represent feature centering without
densifying the observations. `cp_matrix`, `cp_nrow`, `cp_ncol` expose underlying
storage and dimensions. `copo_dense` materializes the centered matrix only for
baselines that need it; `control$max_dense_bytes` can set an explicit guard.

DD selects largest **algebraic** eigenpairs of the hollowed observation Gram
matrix. It uses a matrix operator for large samples, including the correct
centered Gram diagonal. Its `U` is the unscaled refinement coordinate matrix;
`scaled=U sqrt(eigenvalues)` is the initialization coordinate matrix. Canonical
SVD returns `scaled=U singular_values`. K-means uses 20 Hartigan-Wong starts and
100 iterations by default. A nonpositive requested DD eigenvalue makes its
square-root initialization undefined and is reported, rather than repaired.

`copo_kernel_embedding(G, rank, type)` treats `G` as the Gram matrix itself.
Normalized spectral clustering hollows the affinity, normalizes by degrees,
selects the top eigenvectors, and normalizes their rows before K-means.

## Baseline adapter

`fit_benchmark(method, X, embedding, K, seed, control, context)` returns common
status, labels, last labels, iteration, history, warning, timing, and runtime
fields. A single embedding or `list(dd=...,svd=...)` is accepted. `context$kernel`
supplies a kernel. `context$initial` overrides COPO and the named `hard_qda`,
`hard_em`, and `soft_em` initialization diagnostics; it does not alter ordinary
DD+EM. `context$initialization_seed`
allows ordinary DD K-means and COPO to share the same seed. True labels are not
accepted by the numerical fitting API.

Supported IDs are `kmeans`, `spectral`, `dd_spectral`, `copo`, `copo_stable`,
`copo_svd`, `dd_gmm`, `reg_projected_gmm`, `hddc`, `rp_em`, `rp_ensemble`,
`gram_spectral`, `normalized_spectral`, and `ambient_em`. Aliases are
`svd_spectral`, `dd_em`, `regularized_gmm`, and `hollowed_kmeans`.

DD+EM calls the external `mclust::meVVV` API, estimating mixture proportions.
The initialization diagnostic also supplies `hard_qda` (the same shared COPO
engine with ordinary inverse and equal priors), `hard_em` (hard Gaussian
assignment with estimated proportions and a `-2 log proportion` term), and
`soft_em` (the same external full-covariance EM API with explicit diagnostic
initialization). Equal-prior hard QDA and the updated full-inverse COPO are
intentionally identical when their iteration controls and initial labels match.
Regularized projected EM uses an original implementation with a fixed ridge
multiplier (default .01) times the mean global projected marginal sample
variance. It has full component covariances and estimated mixture proportions;
the ridge is not selected using truth. Its likelihood tolerance and iteration
cap are recorded; no monotonicity claim is made for this fixed-ridge update.

HDDC calls the public `HDclassif::hddc` API with `AkjBkQkDk`, BIC dimension
selection, component-specific covariance parameters/subspaces/dimensions,
recorded dimension cap, and raw-coordinate K-means initialization. No package
function bodies are copied or modified. This public-API implementation can
differ numerically from historical accelerated private-namespace adapters.

RP+EM uses a Gaussian projection with each column normalized to unit norm and
target dimension 7. RP ensemble uses 30 fits, mean posterior co-association,
complete linkage, removal of the 10% of points with smallest maximum
off-diagonal affinity, and simultaneous mean-affinity reattachment. Every
constituent fit must succeed; unsuccessful components are retained, and no
consensus is manufactured after dropping them. The single projection is exactly
the ensemble's first fit. All target dimensions, repetition counts, and trimming
fractions are explicit controls, never selected using labels.

Ambient EM uses the external `mixtools::mvnormalmixEM` API and the archived
`p<n/2` applicability guard. The archival package-default initialization remains
the default; `ambient_initialization="kmeans"` is an explicit changed baseline.

Unknown external methods (including externally supplied IFPCA/CHIME) require
`context$external_fit(method,X,K,seed,control)`. Without it their status is
`unavailable`. Missing packages are also `unavailable`; explicitly excluded
settings are `not_applicable`. These are distinct from numerical `failed` and
`nonconverged` outcomes. The worker and collector retain every attempted method.

The files here are original code under the release license. Third-party
packages remain separately installed dependencies under their own licenses.

## Paired log-determinant ablation (R3C3)

`data/logdet_ablation.rds` contains only synthetic DD embeddings, true labels,
and the ten starting partitions for each of the 100 independent datasets used
in the reported comparison. It contains no fitted output and no biological
information. The data have n=200, p=2000, K=2, center distance 6, component
covariances 1.8 I and 0.2 I, and exactly 20% corruption in each start. These
supplied inputs reproduce the same realized trial rather than changing its
random stream. The revised variant calls the shared COPO engine. The historical variant
uses the original quadratic-only fitter in `R/ablation.R`, retaining its
original pseudoinverse behavior when a component covariance becomes singular.
Both retain equal priors, maximum-likelihood covariance estimates, and a
200-update cap. The revised full-log-determinant rule requires positive-definite
covariances. These implementation conventions match the reported experiment. Errors after stopping are explicitly last-recorded diagnostics;
an empty group is recorded as a failure, not a converged fit. Ten starts are
averaged inside each dataset before forming intervals across 100 datasets.

```bash
Rscript logdet_ablation.R results/logdet-ablation
```

This produces the average error/failure comparison and the representative
stepwise scatter plot from dataset 2, initialization 1. The default full `run.py run` also executes this script automatically and
copies its two figures into the run's `plots/` directory. Its separately saved
fits and tables are in `logdet-ablation/`. All other reported
numerical families run through the common task worker; the analytic SNR diagram has no
simulation and its TikZ source is included as `scripts/snr_geometry.tex`.

## Reported-result coverage

| Result in the documents | Code / settings |
|---|---|
| Gaussian decision-boundary illustration | `paper-boundaries`; `scripts/figures.R` |
| Native-dimensional Figure 2 and R3C5 high-dimensional non-Gaussian comparison | `figure2-highdim-original`; native panels use J <= 240 |
| Sparsity comparison table | `sparse-centers` |
| Ambient/projected EM comparison table | `gaussian-em` |
| Phase-transition heatmaps and SNR contours | `snr-phase` |
| Cluster-count selection and c=0.20/0.25/0.30 sensitivity table | `cluster-selection` |
| Random projection and heterogeneous covariance comparisons | `variance-rp`; `spherical-sd` |
| Weak-signal asymptotics with p=1000 | `weak-fixed-p` |
| Kernel circles accuracy and assignment figure | `kernel-circles` |
| Unequal-size Gaussian comparison | `unequal-sizes` |
| Misspecified K and K=2,...,8 comparison | `gaussian-robustness` |
| Initialization sensitivity and convergence curves | `initialization` |
| Balanced single-cell table and pairwise contour figure | `single-cell-first100` |
| Single-cell cap sweep, full dataset, and the repeated cap-1000 table | `single-cell-response`; `single-cell-repeated` |
| Effect of the log determinant: mean curves and example | `logdet_ablation.R` |
| Analytic SNR geometry | `scripts/snr_geometry.tex` (TikZ, no simulation) |

The original separate native-dimensional Figure-2 study is not run twice: its
native settings are already included in the high-dimensional extension. All
methods use the same retained data law and controls. Commented-out figures and
superseded drafts in the LaTeX sources are not additional reported experiments.

## Validation of the streamlined runner

The COPO fitter, covariance calculations, spectral embedding, baseline dispatcher
and cluster-number selection function bodies are unchanged from the numerical
implementation used for the completed experiments. Dataset-seed calculations
match every retained setting, including the paired centered/uncentered designs.
Small Gaussian, kernel, selection and initialization runs have been executed
through fitting, collection and Cairo figure generation. The historical and
updated R3C3 scripts reproduce all 2,000 archived assignment histories and both
mean-error curves to numerical precision. These checks do not claim that every
large Monte Carlo experiment has been rerun during packaging.

The synthetic input fixture can also be regenerated from raw Gaussian samples
and its original seed namespace, using the same DD eigensolver settings:

```bash
Rscript scripts/generate_ablation.R results/regenerated-ablation-inputs.rds
```

The generated object has the same input schema as the supplied fixture; the
second argument to `logdet_ablation.R` selects an alternative fixture. Keeping
an untouched supplied copy avoids changing the run's recorded source identity.
