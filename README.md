BHT/BPM: Post-Hoc Bayesian Hypothesis Testing for Education Experiments
M. Shane Tutwiler & S.Y. Zoe Kao

University of Rhode Island

Overview
This repository contains the manuscript, conference poster, and R code for the Bayesian Hypothesis Testing (BHT) and Bayesian Posterior Matrix (BPM) framework — a post-hoc interpretive method for evaluating statistically significant results from educational experiments, particularly those conducted under underpowered designs.
BHT/BPM is designed for situations where only NHST summary statistics are available (the common case for published studies and legacy data) and where design limitations raise legitimate concerns about whether a significant result reflects genuine evidence or effect size inflation. It is not a general-purpose Bayesian alternative to NHST and is not intended for null or non-significant results. It is a post-selection diagnostic for findings that have already crossed a significance threshold under potentially fragile design conditions.

What the Method Does
Null hypothesis significance testing (NHST) produces a p-value — a tail area under the null sampling distribution — but not the quantity researchers and decision-makers actually want: a posterior probability that the alternative hypothesis is true given the data, P(H_a | D). BHT/BPM fills that gap using only the summary statistics typically reported in published studies.
The framework makes two adjustments before applying Bayes' theorem:
1. Prior rescaling by design adequacy. The prior probability of the alternative hypothesis is scaled by the ratio of the observed sample size to the sample size required for 80% power at the meta-analytically expected effect size (r = N_obs / n_exp). This ratio is passed through a logistic function controlled by a skepticism parameter c. When r = 1 (the study is exactly adequately powered), the scaling factor anchors at 0.80, consistent with the conventional power standard. Studies falling short are penalized proportionally. This is conceptually analogous to inverse variance weighting in meta-analysis: less adequately designed studies receive less evidentiary weight.
2. Effect size shrinkage via Type M correction. Observed effects in underpowered studies are systematically inflated by significance filtering. BHT estimates the Type M exaggeration factor M — the expected ratio of the significant observed effect to the true population effect — and shrinks the observed effect accordingly: d_adj = max(d_exp, d_obs / M). The meta-analytic expected effect d_exp serves as a stability floor for edge cases where shrinkage would otherwise produce a numerically unstable estimate.
These adjusted likelihoods and rescaled priors are combined via Bayes' theorem to yield P(H_a | D) and P(H_0 | D).
The Bayesian Posterior Matrix (BPM) reports this posterior across a grid of skepticism constants (c = 5, 10, 15) and prior orientations (P(H_a) = 0.25, 0.50, 0.75). Because both involve judgment calls, the BPM is the primary recommended output: the robustness of a conclusion across that grid is itself the result.

The Three-Part Typology of BHT/BPM Use Cases
BHT/BPM results tend to fall into one of three interpretive categories:

Cautionary. Severely underpowered design, statistically significant result. BHT diverges sharply from NHST, substantially reducing posterior support for H_a. The significant result likely reflects an inflated estimate rather than robust evidence.
Ambiguous. Moderately powered design. Conclusions are sensitive to both c and P(H_a). Both dimensions of the BPM are doing meaningful work simultaneously. A researcher with domain knowledge about moderators can make a principled prior choice; the BPM makes that reasoning transparent and open to scrutiny.
Validating. Observed effect consistent with meta-analytic expectations, design approaching or meeting the adequacy threshold. BHT and NHST converge, and the method affirms rather than challenges the original conclusion.


Repository Contents
The repository contains three types of files: the manuscript draft (under journal review), the conference poster presented at the Modern Modeling Methods (M3) conference at Fordham University in June 2026, and the R code file containing all functions.

R Functions
All functions are in a single R script organized into three sections.
Section 1: Core BHT/BPM functions (manuscript Appendix A)
bayesian_hypothesis_test() runs a single BHT at a specified skepticism level. It returns P(H_a | D), P(H_0 | D), the Type M factor, the adjusted effect size, the prior scaling factor, and a raw Bayes Factor for diagnostic comparison. Inputs can be supplied as Cohen's d directly or as a raw effect with SD or SE.
bayesian_posterior_matrix() sweeps across the standard 3×3 grid of skepticism levels (c = 5, 10, 15) and prior orientations (P(H_a) = 0.25, 0.50, 0.75), returning a matrix of P(H_a | D) values. This is the primary recommended output for reporting.
Section 2: Cluster-randomized design extension
bht_cluster() extends bayesian_hypothesis_test() for cluster-randomized trials. The required sample size calculation is inflated by the design effect (DE = 1 + (cluster_size − 1) × ICC), the ratio r is computed on cluster counts rather than individuals (since cluster count — not individual N — is the unit of independent replication in a CRT), and SE_d is correspondingly inflated by √DE. All other steps are identical in form to bayesian_hypothesis_test(). The function has been verified to converge to bayesian_hypothesis_test() in the degenerate limit (avg_cluster_size → 1, ICC → 0).
bpm_cluster_classic() is the cluster-engine parallel to bayesian_posterior_matrix(), returning the standard 3×3 BPM table for CRT designs.
Section 3: Fine-grid heatmap BPM
bpm_heatmap() sweeps a 15×15 grid — skepticism values c = 1 through 15, prior values P(H_a) = 0.10 to 0.90 — and returns an object that can be printed or plotted. It supports both the individual-level engine and the cluster-randomized engine. Passing table = TRUE additionally returns the standard 3×3 table for direct comparability with the manuscript's reported results. bpm_heatmap(table = TRUE)$table values are confirmed identical to bayesian_posterior_matrix() output at the shared grid points.
plot.bpm_heatmap() renders the 15×15 grid as a color heatmap using base R image().
All functions in Sections 1–3 use base R only and require no additional packages. The benchmarking simulation in manuscript Appendix C additionally requires rstanarm.

Quick Start
rsource("bht_bpm_cluster_16JUN26.R")

# Single BHT call (illustrative slice)
bayesian_hypothesis_test(
  expected_d = 0.20,
  observed_n = 300,
  observed_d = 0.33,
  skepticism = "low"
)

# Full BPM (recommended output)
bayesian_posterior_matrix(
  expected_d = 0.20,
  observed_n = 300,
  observed_d = 0.33
)

# Cluster-randomized design
bht_cluster(
  expected_d       = 0.20,
  n_clust0         = 45,
  n_clust1         = 45,
  avg_cluster_size = 20,
  icc              = 0.20,
  observed_d       = 0.30,
  skepticism       = "moderate"
)

# Fine-grid heatmap BPM
hm <- bpm_heatmap(
  expected_d = 0.20,
  engine     = "bht",
  observed_n = 300,
  observed_d = 0.33,
  table      = TRUE
)
plot(hm)

Citation

Tutwiler, M. S., & Kao, S. Y. Z. (under review). A post-hoc Bayesian hypothesis testing method for statistically significant results in education experiments.


Contact
M. Shane Tutwiler — University of Rhode Island
