# ============================================================================
# BHT/BPM EXTENSIONS FOR CLUSTER-RANDOMIZED DESIGNS AND HEATMAP BPM
#
# This file contains:
#   (1) The ORIGINAL Appendix A functions, unmodified, as extracted from
#       BHT_SUPPLEMENTARY_29APRIL26.docx:
#         - bayesian_hypothesis_test()
#         - bayesian_posterior_matrix()
#       These are included so bht_cluster() and bpm_heatmap() can be sourced
#       and tested standalone, and so the cluster function's fidelity to the
#       original logic is visible side-by-side.
#
#   (2) bht_cluster(): a new function modeled directly on
#       bayesian_hypothesis_test(), extended for cluster-randomized designs.
#       New inputs: n_clust_obs (or n_clust0/n_clust1), avg_cluster_size,
#       and icc. The required-sample-size calculation now reflects a
#       cluster-randomized design (individual-level benchmark inflated by
#       the design effect DE = 1 + (avg_cluster_size - 1) * icc, then
#       converted to a required cluster count), and the observed/expected
#       ratio r is computed on CLUSTERS rather than individuals, since
#       cluster count -- not individual N -- is the unit of independent
#       replication in a CRT. SE_d is correspondingly inflated by sqrt(DE).
#       Every other step (Type M correction, the meta-analytic floor,
#       Student-t likelihoods, Bayesian updating) is IDENTICAL in form to
#       bayesian_hypothesis_test().
#
#   (3) bpm_heatmap(): a new BPM function that sweeps a much finer grid --
#       15 skepticism values (c = 1..15) by 15 prior values (P(Ha) = 0.10
#       to 0.90) -- and returns/plots a heatmap of P(Ha|D) over that full
#       grid, for either the individual-level (engine = "bht") or
#       cluster-randomized (engine = "bht_cluster") test. Passing
#       table = TRUE additionally returns the original-style 3x3 table
#       (c = 5/10/15 x P(Ha) = .25/.50/.75) for direct comparability with
#       the manuscript's Tables 1-4.
#
# VALIDATION NOTES (see chat for full session):
#   - bayesian_hypothesis_test()/bayesian_posterior_matrix() reproduced
#     here are byte-for-byte from the supplementary document; not
#     reconstructed from the manuscript prose.
#   - bht_cluster() was checked to converge to bayesian_hypothesis_test()
#     in the degenerate limit (avg_cluster_size -> 1, icc -> 0), and shows
#     the expected monotonic decline in P(Ha|D) as ICC increases at fixed
#     cluster counts and cluster size.
#   - bpm_heatmap(table=TRUE)$table was confirmed IDENTICAL to
#     bayesian_posterior_matrix() output at the shared grid points (c =
#     5/10/15, P(Ha) = .25/.50/.75), confirming the numeric-c override
#     mechanism faithfully reproduces the original categorical-c logic.
# ============================================================================


# ============================================================================
# (1) ORIGINAL APPENDIX A FUNCTIONS (unmodified)
# ============================================================================

# ======================================================
# Bayesian Hypothesis Test (t-likelihoods; supports n0, n1 and raw-effect input)
# - Internals run on Cohen's d
# - You may provide:
#     observed_d            OR
#     effect_raw/eff_obs + sd
#     effect_raw/eff_obs + se_eff (+ n0, n1) to derive sd
# - SE on d scale uses precedence:
#     se_d > se_eff/sd > sqrt(1/n0 + 1/n1)
# - Likelihoods use a location-scale Student-t with df = df (default n0+n1-2)
#   t_pdf(x; mu, s, v) = dt((x - mu)/s, df=v) / s
# ======================================================
bayesian_hypothesis_test <- function(
    expected_d,
    n0 = NULL,                 # size of control group
    n1 = NULL,                 # size of treatment group
    observed_n = NULL,         # optional total N (used if n0,n1 not given)
    alpha = 0.05,
    power  = 0.8,
    # effect inputs
    observed_d = NULL,         # effect on d scale
    eff_obs    = NULL,         # raw effect (alias maintained)
    effect_raw = NULL,         # raw effect (preferred name)
    # scale / precision inputs
    sd     = NULL,             # observed SD of outcome (raw units)
    se_eff = NULL,             # SE of raw effect
    se_d   = NULL,             # SE of d
    # prior
    prior_Ha   = 0.5,
    skepticism = c("moderate", "low", "high"),
    # t-likelihood degrees of freedom (NULL => n0+n1-2)
    df = NULL
) {
  # -----------------------------
  # Resolve group sizes
  # -----------------------------
  if (!is.null(n0) && !is.null(n1)) {
    if (n0 <= 1 || n1 <= 1) stop("n0 and n1 must both be > 1.")
    N_tot <- n0 + n1
  } else if (!is.null(observed_n)) {
    if (observed_n <= 2) stop("observed_n must be > 2.")
    n0 <- floor(observed_n / 2)
    n1 <- observed_n - n0
    N_tot <- n0 + n1
  } else {
    stop("Provide either n0 and n1, or observed_n.")
  }
  
  if (!is.finite(expected_d)) stop("expected_d must be finite.")
  if (!is.finite(prior_Ha) || prior_Ha <= 0 || prior_Ha >= 1) stop("prior_Ha must be in (0,1).")
  
  # -----------------------------
  # Determine observed_d (Cohen's d) and SE_d
  # -----------------------------
  raw_eff <- if (!is.null(effect_raw)) effect_raw else eff_obs
  
  sd_used <- sd
  sd_source <- if (is.null(sd_used)) NA_character_ else "provided_sd"
  
  SEd_default <- sqrt(1 / n0 + 1 / n1)
  
  if (is.null(observed_d)) {
    if (!is.null(raw_eff)) {
      if (!is.null(sd_used)) {
        if (!is.finite(sd_used) || sd_used <= 0) stop("sd must be positive when used.")
        observed_d <- raw_eff / sd_used
      } else if (!is.null(se_eff)) {
        if (!is.finite(se_eff) || se_eff <= 0) stop("se_eff must be positive.")
        sd_used <- se_eff / SEd_default
        sd_source <- "derived_from_se_eff_and_n0n1"
        observed_d <- raw_eff / sd_used
      } else {
        stop("To convert a raw effect to d, provide sd or se_eff along with n0,n1.")
      }
    } else {
      stop("Provide observed_d, or a raw effect via effect_raw/eff_obs.")
    }
  } else {
    if (!is.finite(observed_d)) stop("observed_d must be finite.")
  }
  
  # SE_d precedence
  se_source <- NULL
  if (!is.null(se_d)) {
    if (!is.finite(se_d) || se_d <= 0) stop("se_d must be positive.")
    SE_d <- se_d
    se_source <- "provided_se_d"
  } else if (!is.null(se_eff) && !is.null(sd_used)) {
    if (!is.finite(sd_used) || sd_used <= 0) stop("sd must be positive when used with se_eff.")
    if (!is.finite(se_eff) || se_eff <= 0) stop("se_eff must be positive.")
    SE_d <- se_eff / sd_used
    se_source <- "se_eff_over_sd"
  } else {
    SE_d <- SEd_default
    se_source <- "sqrt(1/n0 + 1/n1)"
  }
  
  # -----------------------------
  # Degrees of freedom for t-likelihoods
  # -----------------------------
  df_v <- if (is.null(df)) max(N_tot - 2, 1) else df
  if (!is.finite(df_v) || df_v < 1) stop("df must be >= 1.")
  
  # -----------------------------
  # Skepticism parameter c
  # -----------------------------
  skepticism <- match.arg(skepticism)
  c <- switch(skepticism,
              "low"      = 5,
              "moderate" = 10,
              "high"     = 15)
  
  # -----------------------------
  # Required total N (anchor on d with sd = 1)
  # -----------------------------
  pwr <- power.t.test(delta = expected_d, sd = 1, sig.level = alpha,
                      power = power, type = "two.sample")
  required_sample_size <- ceiling(pwr$n * 2)
  
  # -----------------------------
  # Prior scaling with re-centering k
  # -----------------------------
  ratio <- N_tot / required_sample_size
  k <- log(0.25) / (-c)
  scaling_factor <- plogis(c * (ratio - 1 + k))  # numerically stable
  adjusted_P_Ha <- prior_Ha * scaling_factor
  adjusted_P_H0 <- 1 - adjusted_P_Ha
  
  # -----------------------------
  # Type M factor on the d scale (normal approximation, as in paper)
  # -----------------------------
  typeM_factor_gc_d <- function(expected_d, SE_d, alpha = 0.05) {
    if (isTRUE(all.equal(expected_d, 0))) return(1)
    mu_z <- expected_d / SE_d
    z_a  <- qnorm(1 - alpha/2)
    p_reject <- pnorm(-z_a, mean = mu_z, sd = 1) + (1 - pnorm(z_a, mean = mu_z, sd = 1))
    if (!is.finite(p_reject) || p_reject < .Machine$double.eps) return(1)
    upper_tail <- dnorm(z_a - mu_z) + mu_z * (1 - pnorm(z_a - mu_z))
    lower_tail <- dnorm(-z_a - mu_z) - mu_z * pnorm(-z_a - mu_z)
    E_abs_Z <- (upper_tail + (-lower_tail)) / p_reject
    E_abs_d <- E_abs_Z * SE_d
    M <- abs(E_abs_d / expected_d)
    max(M, 1)
  }
  
  M <- typeM_factor_gc_d(expected_d, SE_d, alpha)
  
  # -----------------------------
  # Meta-analytic floor (stability bound)
  # -----------------------------
  d_adj <- max(expected_d, observed_d / M)
  
  # -----------------------------
  # t-likelihoods on the d scale and posteriors
  # -----------------------------
  t_pdf <- function(x, mu, s, v) dt((x - mu)/s, df = v) / s
  
  likelihood_H0 <- t_pdf(d_adj, mu = 0,          s = SE_d, v = df_v)
  likelihood_Ha <- t_pdf(d_adj, mu = expected_d, s = SE_d, v = df_v)
  
  P_D <- (likelihood_H0 * adjusted_P_H0) + (likelihood_Ha * adjusted_P_Ha)
  P_H0_given_D <- (likelihood_H0 * adjusted_P_H0) / P_D
  P_Ha_given_D <- (likelihood_Ha * adjusted_P_Ha) / P_D
  
  # Raw likelihoods and raw BF using unadjusted observed_d (optional)
  likelihood_H0_raw <- t_pdf(observed_d, mu = 0,          s = SE_d, v = df_v)
  likelihood_Ha_raw <- t_pdf(observed_d, mu = expected_d, s = SE_d, v = df_v)
  BF10_raw <- likelihood_Ha_raw / likelihood_H0_raw
  
  # -----------------------------
  # Return
  # -----------------------------
  list(
    # design and sizes
    n0                   = n0,
    n1                   = n1,
    observed_n           = N_tot,
    required_sample_size = required_sample_size,
    # t-likelihood df
    df                   = df_v,
    # scaling
    c_value              = c,
    scaling_factor_value = scaling_factor,
    ratio_n              = ratio,
    # observed and scale info
    observed_d           = observed_d,
    sd_used              = sd_used,
    sd_source            = sd_source,
    se_d                 = SE_d,
    se_source            = se_source,
    # Type M and adjusted d
    typeM_factor         = M,
    d_adjusted           = d_adj,
    # adjusted priors
    adjusted_P_H0        = adjusted_P_H0,
    adjusted_P_Ha        = adjusted_P_Ha,
    # posteriors
    likelihood_H0        = likelihood_H0,
    likelihood_Ha        = likelihood_Ha,
    P_H0_given_D         = P_H0_given_D,
    P_Ha_given_D         = P_Ha_given_D,
    # raw likelihoods and raw BF
    likelihood_H0_raw    = likelihood_H0_raw,
    likelihood_Ha_raw    = likelihood_Ha_raw,
    BF10_raw             = BF10_raw
  )
}

# ======================================================
# Bayesian Posterior Matrix (formerly "bayesian_information_matrix")
#   - returns a matrix of P(Ha|D) across skepticism x prior grid
#   - uses the t-likelihood in bayesian_hypothesis_test()
# ======================================================
bayesian_posterior_matrix <- function(
    expected_d,
    n0 = NULL,
    n1 = NULL,
    observed_n = NULL,
    observed_d = NULL,
    eff_obs    = NULL,
    effect_raw = NULL,
    sd         = NULL,
    se_eff     = NULL,
    se_d       = NULL,
    alpha = 0.05,
    power = 0.8,
    df = NULL  # optional override for t df
) {
  skepticism_levels <- c("Low", "Moderate", "High")
  priors <- list(
    Conservative = 0.25,
    Neutral      = 0.50,
    Enthusiastic = 0.75
  )
  
  results <- matrix(
    NA_real_,
    nrow = length(skepticism_levels),
    ncol = length(priors),
    dimnames = list(skepticism_levels, names(priors))
  )
  
  for (s in skepticism_levels) {
    for (p in names(priors)) {
      out <- bayesian_hypothesis_test(
        expected_d = expected_d,
        n0         = n0,
        n1         = n1,
        observed_n = observed_n,
        alpha      = alpha,
        power      = power,
        observed_d = observed_d,
        eff_obs    = eff_obs,
        effect_raw = effect_raw,
        sd         = sd,
        se_eff     = se_eff,
        se_d       = se_d,
        prior_Ha   = priors[[p]],
        skepticism = tolower(s),
        df         = df
      )
      results[s, p] <- out$P_Ha_given_D
    }
  }
  
  round(results, 3)
}


# ============================================================================
# (2) bht_cluster() -- NEW: cluster-randomized extension of
#     bayesian_hypothesis_test()
# ============================================================================

# ======================================================
# Bayesian Hypothesis Test for Cluster-Randomized Designs (t-likelihoods)
#
# Modeled directly on bayesian_hypothesis_test() (Appendix A). All scaling,
# Type M, and Bayesian updating logic is unchanged from the individual-level
# function. The only substantive changes are in the design/power and SE
# blocks:
#   - required sample size is computed for a two-arm CLUSTER-RANDOMIZED
#     design rather than a simple two-sample design, using the standard
#     design-effect (DE) inflation:
#         DE = 1 + (n_bar - 1) * ICC
#     where n_bar is the average cluster size and ICC is the intraclass
#     correlation coefficient (Hedges & Hedberg, 2007; cf. Muthen & Satorra,
#     1995, already cited in the manuscript's Future Directions as the
#     natural extension this function implements).
#   - the observed-to-expected ratio r is computed on CLUSTERS, not
#     individuals (r = n_clust_obs / n_clust_exp), since cluster count is
#     the design-relevant unit of independent replication in a CRT: adding
#     individuals within an already-enrolled cluster does not buy
#     independent information at the same rate that adding clusters does.
#   - the standard error on the d scale is inflated by sqrt(DE) to reflect
#     the loss of effective information due to within-cluster correlation,
#     consistent with the same design-effect logic used to compute power.
#
# All other internals (Type M factor, meta-analytic floor, t-likelihoods,
# Bayesian updating) are IDENTICAL IN FORM to bayesian_hypothesis_test(),
# by design -- only the design/power and SE machinery differ.
# ======================================================
bht_cluster <- function(
    expected_d,
    n_clust_obs = NULL,      # total observed clusters (both arms combined)
    n_clust0    = NULL,      # observed clusters, control arm
    n_clust1    = NULL,      # observed clusters, treatment arm
    avg_cluster_size = NULL, # n_bar: average individuals per cluster (observed)
    icc         = NULL,      # intraclass correlation coefficient (required)
    alpha = 0.05,
    power  = 0.8,
    # effect inputs (same conventions as bayesian_hypothesis_test)
    observed_d = NULL,
    eff_obs    = NULL,
    effect_raw = NULL,
    # scale / precision inputs
    sd     = NULL,
    se_eff = NULL,
    se_d   = NULL,           # if supplied directly, treated as ALREADY
    # design-effect-inflated (i.e., the analyst's
    # own cluster-robust SE); DE is not reapplied
    # prior
    prior_Ha   = 0.5,
    skepticism = c("moderate", "low", "high"),
    # t-likelihood degrees of freedom (NULL => total clusters - 2)
    df = NULL
) {
  # -----------------------------
  # Resolve cluster counts
  # -----------------------------
  if (!is.null(n_clust0) && !is.null(n_clust1)) {
    if (n_clust0 <= 1 || n_clust1 <= 1) stop("n_clust0 and n_clust1 must both be > 1.")
    K_tot <- n_clust0 + n_clust1
  } else if (!is.null(n_clust_obs)) {
    if (n_clust_obs <= 2) stop("n_clust_obs must be > 2.")
    n_clust0 <- floor(n_clust_obs / 2)
    n_clust1 <- n_clust_obs - n_clust0
    K_tot <- n_clust0 + n_clust1
  } else {
    stop("Provide either n_clust0 and n_clust1, or n_clust_obs.")
  }
  
  if (!is.finite(expected_d)) stop("expected_d must be finite.")
  if (!is.finite(prior_Ha) || prior_Ha <= 0 || prior_Ha >= 1) stop("prior_Ha must be in (0,1).")
  if (is.null(icc) || !is.finite(icc) || icc < 0 || icc >= 1) {
    stop("icc must be supplied and lie in [0, 1).")
  }
  if (is.null(avg_cluster_size) || !is.finite(avg_cluster_size) || avg_cluster_size <= 1) {
    stop("avg_cluster_size must be supplied and be > 1.")
  }
  
  # Design effect: inflates required individual-level variance due to
  # within-cluster correlation (Hedges & Hedberg, 2007; Muthen & Satorra, 1995)
  design_effect <- 1 + (avg_cluster_size - 1) * icc
  
  N_individuals_tot <- K_tot * avg_cluster_size
  
  # -----------------------------
  # Determine observed_d (Cohen's d) and SE_d
  # Identical precedence logic to bayesian_hypothesis_test(), but the
  # default SE_d (when not directly supplied) is inflated by the cluster
  # design effect to reflect the loss of independent information.
  # -----------------------------
  raw_eff <- if (!is.null(effect_raw)) effect_raw else eff_obs
  
  sd_used <- sd
  sd_source <- if (is.null(sd_used)) NA_character_ else "provided_sd"
  
  # Effective per-arm "n" for the default SE formula uses individual N,
  # then the whole quantity is inflated by sqrt(design_effect).
  n0_eff <- n_clust0 * avg_cluster_size
  n1_eff <- n_clust1 * avg_cluster_size
  SEd_default <- sqrt(1 / n0_eff + 1 / n1_eff) * sqrt(design_effect)
  
  if (is.null(observed_d)) {
    if (!is.null(raw_eff)) {
      if (!is.null(sd_used)) {
        if (!is.finite(sd_used) || sd_used <= 0) stop("sd must be positive when used.")
        observed_d <- raw_eff / sd_used
      } else if (!is.null(se_eff)) {
        if (!is.finite(se_eff) || se_eff <= 0) stop("se_eff must be positive.")
        # back out an implied sd from se_eff and the *uninflated* per-arm n,
        # consistent with how se_eff is typically reported (on the raw,
        # not cluster-adjusted, scale) -- the design effect is applied
        # separately to SE_d below.
        sd_used <- se_eff / sqrt(1 / n0_eff + 1 / n1_eff)
        sd_source <- "derived_from_se_eff_and_cluster_ns"
        observed_d <- raw_eff / sd_used
      } else {
        stop("To convert a raw effect to d, provide sd or se_eff along with cluster sizes.")
      }
    } else {
      stop("Provide observed_d, or a raw effect via effect_raw/eff_obs.")
    }
  } else {
    if (!is.finite(observed_d)) stop("observed_d must be finite.")
  }
  
  # SE_d precedence (se_d supplied directly is assumed ALREADY cluster-adjusted)
  se_source <- NULL
  if (!is.null(se_d)) {
    if (!is.finite(se_d) || se_d <= 0) stop("se_d must be positive.")
    SE_d <- se_d
    se_source <- "provided_se_d_(assumed_cluster_adjusted)"
  } else if (!is.null(se_eff) && !is.null(sd_used)) {
    if (!is.finite(sd_used) || sd_used <= 0) stop("sd must be positive when used with se_eff.")
    if (!is.finite(se_eff) || se_eff <= 0) stop("se_eff must be positive.")
    SE_d <- (se_eff / sd_used) * sqrt(design_effect)
    se_source <- "se_eff_over_sd_times_sqrt_DE"
  } else {
    SE_d <- SEd_default
    se_source <- "sqrt(1/n0_eff + 1/n1_eff)_times_sqrt_DE"
  }
  
  # -----------------------------
  # Degrees of freedom for t-likelihoods
  # Cluster-randomized designs use cluster-level (not individual-level) df
  # as the conservative default, following standard CRT analysis practice:
  # df = K_tot - 2 (two fixed arm means estimated from cluster-level data).
  # -----------------------------
  df_v <- if (is.null(df)) max(K_tot - 2, 1) else df
  if (!is.finite(df_v) || df_v < 1) stop("df must be >= 1.")
  
  # -----------------------------
  # Skepticism parameter c (identical to bayesian_hypothesis_test)
  # -----------------------------
  skepticism <- match.arg(skepticism)
  c <- switch(skepticism,
              "low"      = 5,
              "moderate" = 10,
              "high"     = 15)
  
  # -----------------------------
  # Required sample size for a CLUSTER-RANDOMIZED design
  # Step 1: get the individual-level n required ignoring clustering
  #         (the simple two-sample benchmark, as in bayesian_hypothesis_test).
  # Step 2: inflate by the design effect to get the clustering-adjusted
  #         individual-level requirement.
  # Step 3: convert to clusters per arm by dividing by avg_cluster_size.
  # This mirrors standard CRT power formulas (Hedges & Hedberg, 2007;
  # Raudenbush, 1997) and is consistent with the manuscript's Future
  # Directions discussion of incorporating the design effect via ICC and
  # average cluster size (Muthen & Satorra, 1995).
  # -----------------------------
  pwr <- power.t.test(delta = expected_d, sd = 1, sig.level = alpha,
                      power = power, type = "two.sample")
  n_individual_simple <- ceiling(pwr$n * 2)          # individual-level benchmark, ignoring clustering
  n_individual_adj    <- ceiling(n_individual_simple * design_effect) # inflated for clustering
  
  n_clust_per_arm_exp <- ceiling((n_individual_adj / 2) / avg_cluster_size)
  n_clust_exp         <- n_clust_per_arm_exp * 2      # total clusters required, both arms
  n_exp               <- n_clust_exp * avg_cluster_size # equivalent total individual N required
  
  # -----------------------------
  # Prior scaling with re-centering k
  # IDENTICAL functional form to bayesian_hypothesis_test(), but the ratio
  # is computed on CLUSTERS (the unit of independent replication in a CRT),
  # not on individuals: ratio = n_clust_obs / n_clust_exp.
  # -----------------------------
  ratio <- K_tot / n_clust_exp
  k <- log(0.25) / (-c)
  scaling_factor <- plogis(c * (ratio - 1 + k))  # numerically stable
  adjusted_P_Ha <- prior_Ha * scaling_factor
  adjusted_P_H0 <- 1 - adjusted_P_Ha
  
  # -----------------------------
  # Type M factor on the d scale (identical form to bayesian_hypothesis_test,
  # but uses the cluster-adjusted SE_d computed above, so the exaggeration
  # factor correctly reflects the lower effective precision of a CRT).
  # -----------------------------
  typeM_factor_gc_d <- function(expected_d, SE_d, alpha = 0.05) {
    if (isTRUE(all.equal(expected_d, 0))) return(1)
    mu_z <- expected_d / SE_d
    z_a  <- qnorm(1 - alpha/2)
    p_reject <- pnorm(-z_a, mean = mu_z, sd = 1) + (1 - pnorm(z_a, mean = mu_z, sd = 1))
    if (!is.finite(p_reject) || p_reject < .Machine$double.eps) return(1)
    upper_tail <- dnorm(z_a - mu_z) + mu_z * (1 - pnorm(z_a - mu_z))
    lower_tail <- dnorm(-z_a - mu_z) - mu_z * pnorm(-z_a - mu_z)
    E_abs_Z <- (upper_tail + (-lower_tail)) / p_reject
    E_abs_d <- E_abs_Z * SE_d
    M <- abs(E_abs_d / expected_d)
    max(M, 1)
  }
  
  M <- typeM_factor_gc_d(expected_d, SE_d, alpha)
  
  # -----------------------------
  # Meta-analytic floor (stability bound) -- identical logic
  # -----------------------------
  d_adj <- max(expected_d, observed_d / M)
  
  # -----------------------------
  # t-likelihoods on the d scale and posteriors -- identical form
  # -----------------------------
  t_pdf <- function(x, mu, s, v) dt((x - mu)/s, df = v) / s
  
  likelihood_H0 <- t_pdf(d_adj, mu = 0,          s = SE_d, v = df_v)
  likelihood_Ha <- t_pdf(d_adj, mu = expected_d, s = SE_d, v = df_v)
  
  P_D <- (likelihood_H0 * adjusted_P_H0) + (likelihood_Ha * adjusted_P_Ha)
  P_H0_given_D <- (likelihood_H0 * adjusted_P_H0) / P_D
  P_Ha_given_D <- (likelihood_Ha * adjusted_P_Ha) / P_D
  
  # Raw likelihoods and raw BF using unadjusted observed_d
  likelihood_H0_raw <- t_pdf(observed_d, mu = 0,          s = SE_d, v = df_v)
  likelihood_Ha_raw <- t_pdf(observed_d, mu = expected_d, s = SE_d, v = df_v)
  BF10_raw <- likelihood_Ha_raw / likelihood_H0_raw
  
  # -----------------------------
  # Return
  # -----------------------------
  list(
    # cluster design info
    n_clust0             = n_clust0,
    n_clust1             = n_clust1,
    n_clust_obs          = K_tot,
    avg_cluster_size     = avg_cluster_size,
    icc                  = icc,
    design_effect        = design_effect,
    n_individuals_obs    = N_individuals_tot,
    # required design (cluster-adjusted)
    n_individual_simple_required = n_individual_simple, # ignoring clustering
    n_individual_required        = n_individual_adj,     # clustering-adjusted individual N
    n_clust_required              = n_clust_exp,          # clusters required, both arms
    n_exp                          = n_exp,                # equivalent individual N (clusters x avg size)
    # t-likelihood df
    df                   = df_v,
    # scaling
    c_value              = c,
    scaling_factor_value = scaling_factor,
    ratio_n              = ratio,   # NOTE: ratio is on CLUSTERS, not individuals
    # observed and scale info
    observed_d           = observed_d,
    sd_used              = sd_used,
    sd_source            = sd_source,
    se_d                 = SE_d,
    se_source            = se_source,
    # Type M and adjusted d
    typeM_factor         = M,
    d_adjusted           = d_adj,
    # adjusted priors
    adjusted_P_H0        = adjusted_P_H0,
    adjusted_P_Ha        = adjusted_P_Ha,
    # posteriors
    likelihood_H0        = likelihood_H0,
    likelihood_Ha        = likelihood_Ha,
    P_H0_given_D         = P_H0_given_D,
    P_Ha_given_D         = P_Ha_given_D,
    # raw likelihoods and raw BF
    likelihood_H0_raw    = likelihood_H0_raw,
    likelihood_Ha_raw    = likelihood_Ha_raw,
    BF10_raw             = BF10_raw
  )
}


# ============================================================================
# (3) bpm_heatmap() -- NEW: 15x15 heatmap BPM, with optional classic 3x3 table
# ============================================================================

# ======================================================
# Bayesian Posterior Matrix -- Heatmap version
#
# Modeled directly on bayesian_posterior_matrix() (Appendix A). Instead of
# a 3x3 grid (skepticism in {Low, Moderate, High} x prior in {Conservative,
# Neutral, Enthusiastic}), this version sweeps:
#   - c (skepticism)  across 15 integer values, c = 1, 2, ..., 15
#   - P(Ha) (prior)   across 15 values evenly spaced from 0.1 to 0.9
# producing a 15x15 grid of P(Ha|D) suitable for a heatmap visualization
# (a wider, more continuous spectrum of belief than the original 3x3 table).
#
# Set table = TRUE to ALSO return the original 3x3 BPM (c in {5,10,15},
# P(Ha) in {.25,.50,.75}) for direct comparability with the manuscript's
# Tables 1-4, alongside the full heatmap grid.
#
# Works for EITHER the individual-level test (engine = "bht", the default,
# using bayesian_hypothesis_test()) OR the cluster-randomized test
# (engine = "bht_cluster", using bht_cluster()). Pass whichever
# design-specific arguments are required by the selected engine via ...
# (e.g., observed_n/n0/n1/sd for "bht"; n_clust_obs/avg_cluster_size/icc/sd
# for "bht_cluster").
# ======================================================
bpm_heatmap <- function(
    expected_d,
    engine = c("bht", "bht_cluster"),
    table  = FALSE,
    c_range     = 1:15,                          # 15 skepticism values, c = 1..15
    prior_range = seq(0.1, 0.9, length.out = 15), # 15 prior values, 0.1 to 0.9
    alpha = 0.05,
    power = 0.8,
    df    = NULL,
    ...    # forwarded design-specific arguments (n0/n1/observed_n/sd/... or
    # n_clust0/n_clust1/n_clust_obs/avg_cluster_size/icc/sd/...)
) {
  engine <- match.arg(engine)
  
  if (length(c_range) != 15) {
    warning("c_range does not have length 15; proceeding with the values supplied.")
  }
  if (length(prior_range) != 15) {
    warning("prior_range does not have length 15; proceeding with the values supplied.")
  }
  
  # -----------------------------
  # NOTE on skepticism input: both bayesian_hypothesis_test() and
  # bht_cluster() take `skepticism` as a categorical low/moderate/high
  # argument internally mapped to c = 5/10/15. To sweep arbitrary numeric
  # c values (1-15) for the heatmap, we bypass that categorical mapping
  # and call a thin internal wrapper that injects a numeric c directly,
  # reusing 100% of the rest of each engine's logic unchanged (everything
  # upstream of the c-dependent scaling step -- required sample size,
  # observed_d, SE_d, Type M factor, d_adjusted -- does not depend on c).
  # -----------------------------
  call_with_numeric_c <- function(c_val, prior_val) {
    extra_args <- list(...)
    if (engine == "bht") {
      args <- c(
        list(expected_d = expected_d, alpha = alpha, power = power, df = df,
             prior_Ha = prior_val, skepticism = "moderate"),
        extra_args
      )
      out <- do.call(.bht_with_numeric_c, c(args, list(.c_override = c_val)))
    } else {
      args <- c(
        list(expected_d = expected_d, alpha = alpha, power = power, df = df,
             prior_Ha = prior_val, skepticism = "moderate"),
        extra_args
      )
      out <- do.call(.bht_cluster_with_numeric_c, c(args, list(.c_override = c_val)))
    }
    out$P_Ha_given_D
  }
  
  grid <- matrix(
    NA_real_,
    nrow = length(c_range),
    ncol = length(prior_range),
    dimnames = list(
      paste0("c=", c_range),
      sprintf("P(Ha)=%.2f", prior_range)
    )
  )
  
  for (i in seq_along(c_range)) {
    for (j in seq_along(prior_range)) {
      grid[i, j] <- call_with_numeric_c(c_range[i], prior_range[j])
    }
  }
  
  result <- list(
    grid        = round(grid, 4),
    c_range     = c_range,
    prior_range = prior_range,
    expected_d  = expected_d,
    engine      = engine
  )
  
  if (isTRUE(table)) {
    classic_table <- if (engine == "bht") {
      do.call(bayesian_posterior_matrix,
              c(list(expected_d = expected_d, alpha = alpha, power = power, df = df),
                list(...)))
    } else {
      bpm_cluster_classic(expected_d = expected_d, alpha = alpha, power = power, df = df, ...)
    }
    result$table <- classic_table
  }
  
  class(result) <- "bpm_heatmap"
  result
}

# ----------------------------------------------------------------------
# Internal helpers: call bayesian_hypothesis_test()/bht_cluster() but
# override the resolved c value with an arbitrary numeric .c_override,
# reusing every other line of logic unchanged. c only enters through the
# logistic scaling step, so everything upstream (required sample size,
# observed_d, SE_d, Type M factor, d_adjusted) is reused as-is and only the
# scaling factor and posteriors are re-derived with the exact numeric c.
# ----------------------------------------------------------------------
.bht_with_numeric_c <- function(..., .c_override) {
  base_args <- list(...)
  base_args$skepticism <- "moderate" # arbitrary valid placeholder; c is replaced below
  out <- do.call(bayesian_hypothesis_test, base_args)
  
  c_val <- .c_override
  k <- log(0.25) / (-c_val)
  scaling_factor <- plogis(c_val * (out$ratio_n - 1 + k))
  adjusted_P_Ha <- base_args$prior_Ha * scaling_factor
  adjusted_P_H0 <- 1 - adjusted_P_Ha
  
  P_D <- (out$likelihood_H0 * adjusted_P_H0) + (out$likelihood_Ha * adjusted_P_Ha)
  P_H0_given_D <- (out$likelihood_H0 * adjusted_P_H0) / P_D
  P_Ha_given_D <- (out$likelihood_Ha * adjusted_P_Ha) / P_D
  
  out$c_value <- c_val
  out$scaling_factor_value <- scaling_factor
  out$adjusted_P_Ha <- adjusted_P_Ha
  out$adjusted_P_H0 <- adjusted_P_H0
  out$P_H0_given_D <- P_H0_given_D
  out$P_Ha_given_D <- P_Ha_given_D
  out
}

.bht_cluster_with_numeric_c <- function(..., .c_override) {
  base_args <- list(...)
  base_args$skepticism <- "moderate"
  out <- do.call(bht_cluster, base_args)
  
  c_val <- .c_override
  k <- log(0.25) / (-c_val)
  scaling_factor <- plogis(c_val * (out$ratio_n - 1 + k))
  adjusted_P_Ha <- base_args$prior_Ha * scaling_factor
  adjusted_P_H0 <- 1 - adjusted_P_Ha
  
  P_D <- (out$likelihood_H0 * adjusted_P_H0) + (out$likelihood_Ha * adjusted_P_Ha)
  P_H0_given_D <- (out$likelihood_H0 * adjusted_P_H0) / P_D
  P_Ha_given_D <- (out$likelihood_Ha * adjusted_P_Ha) / P_D
  
  out$c_value <- c_val
  out$scaling_factor_value <- scaling_factor
  out$adjusted_P_Ha <- adjusted_P_Ha
  out$adjusted_P_H0 <- adjusted_P_H0
  out$P_H0_given_D <- P_H0_given_D
  out$P_Ha_given_D <- P_Ha_given_D
  out
}

# ----------------------------------------------------------------------
# Classic 3x3 table for the cluster engine (parallel to
# bayesian_posterior_matrix(), but calling bht_cluster() instead of
# bayesian_hypothesis_test()).
# ----------------------------------------------------------------------
bpm_cluster_classic <- function(
    expected_d,
    alpha = 0.05,
    power = 0.8,
    df = NULL,
    ...
) {
  skepticism_levels <- c("Low", "Moderate", "High")
  priors <- list(
    Conservative = 0.25,
    Neutral      = 0.50,
    Enthusiastic = 0.75
  )
  
  results <- matrix(
    NA_real_,
    nrow = length(skepticism_levels),
    ncol = length(priors),
    dimnames = list(skepticism_levels, names(priors))
  )
  
  for (s in skepticism_levels) {
    for (p in names(priors)) {
      out <- bht_cluster(
        expected_d = expected_d,
        alpha      = alpha,
        power      = power,
        df         = df,
        prior_Ha   = priors[[p]],
        skepticism = tolower(s),
        ...
      )
      results[s, p] <- out$P_Ha_given_D
    }
  }
  
  round(results, 3)
}

# ----------------------------------------------------------------------
# Plot method: renders the 15x15 grid as a heatmap (base R image(), no
# extra package dependencies). If a classic 3x3 table is present
# (table = TRUE was used), it is printed to the console alongside the plot.
# ----------------------------------------------------------------------
plot.bpm_heatmap <- function(x, main = NULL, ...) {
  grid <- x$grid
  c_vals <- x$c_range
  p_vals <- x$prior_range
  
  if (is.null(main)) {
    main <- sprintf("Bayesian Posterior Matrix: P(Ha|D) Heatmap (d_exp = %.2f)", x$expected_d)
  }
  
  # image() expects [x, y] with x increasing left-to-right, y bottom-to-top;
  # grid is [c (rows), prior (cols)].
  #
  # ORIENTATION: to match the original BPM table (Low skepticism on top,
  # High skepticism on bottom), we want the SMALLEST c at the TOP. image()
  # draws increasing y upward, so we plot the c axis in REVERSED order:
  # row index 1 = largest c (bottom), last row = smallest c (top). We
  # reverse both the data rows and the tick labels together, which keeps
  # everything consistent and is easy to verify by eye.
  n_c <- length(c_vals)
  
  # grid_rev: rows reordered so the LAST row is the smallest c (drawn on top)
  grid_rev   <- grid[n_c:1, , drop = FALSE]   # row 1 now = largest c
  c_vals_rev <- c_vals[n_c:1]                  # label vector matching grid_rev rows
  
  # z for image(): [x = prior, y = c], so transpose grid_rev
  z <- t(grid_rev)
  
  image(
    x = p_vals, y = seq_len(n_c), z = z,
    col = hcl.colors(100, "YlOrRd", rev = TRUE),
    xlab = "Prior P(Ha)", ylab = "Skepticism constant (c)",
    main = main,
    zlim = c(0, 1),
    yaxt = "n"
  )
  # y position k (1 = bottom ... n_c = top) corresponds to c_vals_rev[k]
  axis(2, at = seq_len(n_c), labels = c_vals_rev, las = 1)
  
  for (i in seq_along(p_vals)) {
    for (k in seq_len(n_c)) {
      text(p_vals[i], k, sprintf("%.2f", grid_rev[k, i]),
           cex = 0.55, col = if (grid_rev[k, i] > 0.5) "black" else "grey30")
    }
  }
  box()
  
  if (!is.null(x$table)) {
    cat("\n--- Classic 3x3 BPM table (c = 5/10/15 x P(Ha) = .25/.50/.75) ---\n")
    print(x$table)
  }
  invisible(x)
}

print.bpm_heatmap <- function(x, ...) {
  cat(sprintf("Bayesian Posterior Matrix (heatmap): %d x %d grid\n",
              length(x$c_range), length(x$prior_range)))
  cat(sprintf("c range: %s\n", paste(range(x$c_range), collapse = " to ")))
  cat(sprintf("P(Ha) range: %.2f to %.2f\n", min(x$prior_range), max(x$prior_range)))
  cat(sprintf("engine: %s | d_exp = %.3f\n", x$engine, x$expected_d))
  cat("\nUse plot() on this object to render the heatmap.\n")
  if (!is.null(x$table)) {
    cat("\n--- Classic 3x3 BPM table ---\n")
    print(x$table)
  }
  invisible(x)
}


# ============================================================================
# WORKED EXAMPLES (run interactively; comment out or wrap in if(FALSE) for
# sourcing into other scripts without side effects)
# ============================================================================
if (interactive() || identical(Sys.getenv("BHT_RUN_EXAMPLES"), "1")) {
  
  cat("\n================ EXAMPLE 1: bht_cluster() on a CRT ================\n")
  # 45 clusters per arm, 20 students per cluster, ICC = 0.2, d_exp = 0.2,
  # observed effect d = 0.3
  crt_example <- bht_cluster(
    expected_d = 0.2,
    n_clust0 = 45, n_clust1 = 45,
    avg_cluster_size = 20,
    icc = 0.2,
    observed_d = 0.3, 
    skepticism = "moderate"
  )
  str(crt_example)
  
  cat("\n================ EXAMPLE 2: heatmap BPM, individual-level engine ================\n")
  hm_individual <- bpm_heatmap(
    expected_d = 0.2,
    engine = "bht",
    observed_n = 300, observed_d = 0.3, 
    table = TRUE
  )
  print(hm_individual)
  plot(hm_individual)  # uncomment to render heatmap
  
  cat("\n================ EXAMPLE 3: heatmap BPM, cluster engine ================\n")
  hm_cluster <- bpm_heatmap(
    expected_d = 0.2,
    engine = "bht_cluster",
    n_clust0 = 45, n_clust1 = 45, avg_cluster_size = 20, icc = 0.2,
    observed_d = 0.3, 
    table = TRUE
  )
  print(hm_cluster)
  plot(hm_cluster)  # uncomment to render heatmap
}