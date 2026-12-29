# Pharmequity — Allele-Frequency Disparity Evaluation Report Card

## 0. Run provenance & reproducibility

> **Provenance notice.** Datasets marked `synthetic` or `derived` (synthetic_gnomad_like, synthetic_gtex_like) are simulated / computed views, not empirical measurements. Their results validate the framework's behaviour; they must not be cited as findings about real populations.

| dataset | release | provenance | variants | populations | sha256 |
|---|---|---|---|---|---|
| gnomAD | gnomAD export in repo (version not recorded) | real | 1 | 10 | 98cdfbd95bfa |
| synthetic_gnomad_like | synthetic archetypes @ gnomAD-like panel sizes | synthetic | 10 | 10 |  |
| synthetic_gtex_like | same archetypes @ GTEx v8 panel sizes (2 x donors) | synthetic | 10 | 4 |  |

- Config fingerprint (scorecard): `340ca7a30ef6`
- Seed: 42; Monte Carlo draws: 4999; CI level: 0.95
- Calibration population (default): `nfe`; zygosity for F7: `recessive`; tau grid: [0.0001, 0.0005, 0.001, 0.005, 0.01, 0.05]
- Environment: pharmequity 0.1.0, python 3.12.3, numpy 2.4.4, scipy 1.17.1, pandas 3.0.2

Scorecard thresholds: `min_supported_ratio=2.0`, `alpha=0.05`, `fst_threshold=0.05`, `primary_tau=0.01`, `primary_policy_prefix=calibration:`, `material_shortfall_per_10k=10.0`, `material_ratio=2.0`, `material_absolute_floor_per_10k=1.0`

**Warnings**

- [synthetic_gtex_like] gtex_weighted policy skipped; missing populations ['nfe', 'afr', 'eas'].
- [synthetic_gnomad_like] provenance='synthetic': results are NOT empirical measurements of real populations.
- [synthetic_gtex_like] provenance='synthetic': results are NOT empirical measurements of real populations.

## 1. Scorecard

Flags (same rules for every variant): **F1** Conservative (Wilson, Bonferroni) lower bound on max/min ratio >= threshold; **F2** Monte Carlo homogeneity test significant after BH correction; **F3** Mean pairwise Hudson Fst >= threshold; **F4** At least one population's panel is below its detection floor; **F5** Primary policy + tau excludes a variant that a population's CI lower bound meets; **F6** At least one population's AF CI straddles tau; **F7** Primary policy materially under-predicts actionable-genotype rate (conservative CI comparison).

Classification: `ACTIONABLE_DISPARITY` = supported disparity **and** dashboard impact; `DISPARITY_LOW_IMPACT`; `INCONCLUSIVE_POWER` (panel too small to say); `NO_EVIDENCE_OF_DISPARITY` (only meaningful if F4 and F6 are both ✗).

### gnomAD  _(provenance: real)_

Classification counts: ACTIONABLE_DISPARITY=1, DISPARITY_LOW_IMPACT=0, INCONCLUSIVE_POWER=0, NO_EVIDENCE_OF_DISPARITY=0

| variant | gene | class | F1 | F2 | F3 | F4 | F5 | F6 | F7 | naive ratio | ratio LB | Fst | p (MC, BH) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CYP2C19_M1V_start_lost | CYP2C19 | ACTIONABLE_DISPARITY | ✓ | ✓ | · | ✓ | ✓ | · | ✓ | ∞ | 62.2 | 0.00884 | 0.0002 |

### synthetic_gnomad_like  _(provenance: synthetic)_

Classification counts: ACTIONABLE_DISPARITY=5, DISPARITY_LOW_IMPACT=2, INCONCLUSIVE_POWER=2, NO_EVIDENCE_OF_DISPARITY=1

| variant | gene | class | F1 | F2 | F3 | F4 | F5 | F6 | F7 | naive ratio | ratio LB | Fst | p (MC, BH) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SYNTH_COMMON_UNIFORM | SYNTHETIC | NO_EVIDENCE_OF_DISPARITY | · | · | · | · | · | · | · | 1.02 | 1 | -0.000122 | 0.709 |
| SYNTH_COMMON_AFR_HIGH | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | ✓ | · | · | · | ✓ | 8.97 | 8.57 | 0.204 | 0.000286 |
| SYNTH_COMMON_EUR_HIGH | SYNTHETIC | DISPARITY_LOW_IMPACT | ✓ | ✓ | ✓ | · | · | · | · | 9.02 | 8.49 | 0.117 | 0.000286 |
| SYNTH_COMMON_NFE_LOW | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | · | · | · | · | ✓ | 7.75 | 7.32 | 0.0275 | 0.000286 |
| SYNTH_MODERATE_SAS_HIGH | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | · | · | · | ✓ | ✓ | 5.63 | 3.81 | 0.0145 | 0.000286 |
| SYNTH_RARE_EAS_HIGH | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | · | ✓ | ✓ | ✓ | ✓ | 20.5 | 17.2 | 0.0101 | 0.000286 |
| SYNTH_RARE_FLAT | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | · | · | ∞ | 1 | 5.74e-05 | 0.959 |
| SYNTH_VERY_RARE_FLAT | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | · | · | ∞ | 1 | -1.89e-05 | 0.846 |
| SYNTH_RARE_NFE_ONLY | SYNTHETIC | DISPARITY_LOW_IMPACT | ✓ | ✓ | · | ✓ | · | · | · | ∞ | 33.7 | 0.00286 | 0.000286 |
| SYNTH_GRADIENT | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | · | · | · | · | ✓ | 6.16 | 5.46 | 0.014 | 0.000286 |

### synthetic_gtex_like  _(provenance: synthetic)_

Classification counts: ACTIONABLE_DISPARITY=3, DISPARITY_LOW_IMPACT=1, INCONCLUSIVE_POWER=6, NO_EVIDENCE_OF_DISPARITY=0

| variant | gene | class | F1 | F2 | F3 | F4 | F5 | F6 | F7 | naive ratio | ratio LB | Fst | p (MC, BH) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SYNTH_COMMON_UNIFORM | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | · | · | 3.42 | 1 | 0.0152 | 0.645 |
| SYNTH_COMMON_AFR_HIGH | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | ✓ | ✓ | · | · | ✓ | 5.97 | 4.2 | 0.279 | 0.000667 |
| SYNTH_COMMON_EUR_HIGH | SYNTHETIC | DISPARITY_LOW_IMPACT | · | ✓ | ✓ | ✓ | · | ✓ | · | 10.8 | 1.66 | 0.137 | 0.000667 |
| SYNTH_COMMON_NFE_LOW | SYNTHETIC | ACTIONABLE_DISPARITY | ✓ | ✓ | ✓ | ✓ | · | ✓ | ✓ | ∞ | 2.93 | 0.0536 | 0.000667 |
| SYNTH_MODERATE_SAS_HIGH | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | ✓ | · | 6.44 | 1 | -0.0266 | 0.398 |
| SYNTH_RARE_EAS_HIGH | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | ✓ | · | ∞ | 1 | -0.00162 | 0.152 |
| SYNTH_RARE_FLAT | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | ✓ | · | ∞ | 1 | n/a | 1 |
| SYNTH_VERY_RARE_FLAT | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | ✓ | · | ∞ | 1 | n/a | 1 |
| SYNTH_RARE_NFE_ONLY | SYNTHETIC | INCONCLUSIVE_POWER | · | · | · | ✓ | · | ✓ | · | ∞ | 1 | 0.0021 | 0.645 |
| SYNTH_GRADIENT | SYNTHETIC | ACTIONABLE_DISPARITY | · | ✓ | · | ✓ | · | ✓ | ✓ | ∞ | 1.59 | 0.043 | 0.001 |

## 2. Dataset representation

| dataset | n_populations | total_allele_number | dominant_population | dominant_share | effective_n_populations | smallest_population | smallest_panel_alleles | largest_to_smallest_panel_ratio |
|---|---|---|---|---|---|---|---|---|
| gnomAD | 10 | 1,613,130 | nfe | 0.731 | 1.83 | ami | 912 | 1.29e+03 |
| synthetic_gnomad_like | 10 | 1,613,130 | nfe | 0.731 | 1.83 | ami | 912 | 1.29e+03 |
| synthetic_gtex_like | 4 | 1,676 | EUR_AMERICAN | 0.853 | 1.35 | OTHER_OR_UNREPORTED | 16 | 89.4 |

Harmonised panel composition (gnomAD allele number vs GTEx v8 donors; GTEx composition from Science 369:1318, 'OTHER' derived by subtraction):

| group | gnomAD share | GTEx v8 donor share |
|---|---|---|
| AFR | 0.0465 | 0.123 |
| AMR | 0.0372 | 0 |
| ASN | 0.0842 | 0.0143 |
| EUR | 0.771 | 0.853 |
| OTHER | 0.0612 | 0.00955 |

Total variation distance between the two compositions: **0.159**.

Smallest panels (rare-variant resolution = allele frequency at which 5 copies are expected):

| dataset | population | allele_number | share | min_resolvable_af |
|---|---|---|---|---|
| synthetic_gtex_like | OTHER_OR_UNREPORTED | 16 | 0.00955 | 0.312 |
| synthetic_gtex_like | ASIAN_AMERICAN | 24 | 0.0143 | 0.208 |
| synthetic_gtex_like | AFR_AMERICAN | 206 | 0.123 | 0.0243 |
| gnomAD | ami | 912 | 0.000565 | 0.00548 |
| synthetic_gnomad_like | ami | 912 | 0.000565 | 0.00548 |
| synthetic_gnomad_like | mid | 5,758 | 0.00357 | 0.000868 |
| gnomAD | mid | 5,758 | 0.00357 | 0.000868 |
| gnomAD | asj | 29,564 | 0.0183 | 0.000169 |
| synthetic_gnomad_like | asj | 29,564 | 0.0183 | 0.000169 |

## 3. Methods & concordance

| method | question it answers | known failure regime |
|---|---|---|
| Naive max/min ratio | How many times higher is the highest-AF group than the lowest? | Infinite when any group has 0 observed copies; inflated by small panels. Needs a CI. |
| Interval ratio (lower bound) | What ratio can the data *guarantee*? (Wilson, Bonferroni) | Conservative; low power on small panels by design. |
| Variance / KL vs calibration | Overall spread; gap from the calibration group. | Ignores sampling uncertainty; dominated by common variants. |
| Chi-square homogeneity (asymptotic) | Do all groups share one AF? | Invalid when expected counts < 5 (rare variant x small panel). |
| Chi-square homogeneity (Monte Carlo) | Same statistic; simulated null. | Valid for rare variants; approximate (pooled AF is estimated). |
| Hudson Fst (mean pairwise) | How strongly does ancestry structure the AF? | Bounded by allele frequency; near 0 for rare alleles even at 10x ratios. |
| Log odds ratio vs calibration | Per-group effect size with CI (Haldane-Anscombe). | Odds ratio approximates frequency ratio only for rare alleles. |

Spearman rank correlation between methods across variants (1 = methods rank variants identically; negative = they disagree on which variants matter). Computed per dataset; needs >= 4 variants.

**synthetic_gnomad_like**

| method | naive_ratio | interval_ratio_lb | variance | max_kl_vs_calibration | chi2 | cramers_v | mean_pairwise_fst | absolute_diff |
|---|---|---|---|---|---|---|---|---|
| naive_ratio | 1 | 0.22 | -0.5 | -0.17 | -0.36 | -0.36 | -0.21 | -0.5 |
| interval_ratio_lb | 0.22 | 1 | 0.45 | 0.58 | 0.58 | 0.58 | 0.53 | 0.45 |
| variance | -0.5 | 0.45 | 1 | 0.89 | 0.94 | 0.94 | 0.92 | 1 |
| max_kl_vs_calibration | -0.17 | 0.58 | 0.89 | 1 | 0.95 | 0.95 | 0.99 | 0.89 |
| chi2 | -0.36 | 0.58 | 0.94 | 0.95 | 1 | 1 | 0.94 | 0.94 |
| cramers_v | -0.36 | 0.58 | 0.94 | 0.95 | 1 | 1 | 0.94 | 0.94 |
| mean_pairwise_fst | -0.21 | 0.53 | 0.92 | 0.99 | 0.94 | 0.94 | 1 | 0.92 |
| absolute_diff | -0.5 | 0.45 | 1 | 0.89 | 0.94 | 0.94 | 0.92 | 1 |

**synthetic_gtex_like**

| method | naive_ratio | interval_ratio_lb | variance | max_kl_vs_calibration | chi2 | cramers_v | mean_pairwise_fst | absolute_diff |
|---|---|---|---|---|---|---|---|---|
| naive_ratio | 1 | -0.18 | -0.7 | -0.37 | -0.29 | -0.29 | -0.18 | -0.7 |
| interval_ratio_lb | -0.18 | 1 | 0.75 | 0.88 | 0.89 | 0.89 | 0.91 | 0.73 |
| variance | -0.7 | 0.75 | 1 | 0.9 | 0.84 | 0.84 | 0.83 | 0.99 |
| max_kl_vs_calibration | -0.37 | 0.88 | 0.9 | 1 | 0.98 | 0.98 | 0.88 | 0.89 |
| chi2 | -0.29 | 0.89 | 0.84 | 0.98 | 1 | 1 | 0.79 | 0.82 |
| cramers_v | -0.29 | 0.89 | 0.84 | 0.98 | 1 | 1 | 0.79 | 0.82 |
| mean_pairwise_fst | -0.18 | 0.91 | 0.83 | 0.88 | 0.79 | 0.79 | 1 | 0.81 |
| absolute_diff | -0.7 | 0.73 | 0.99 | 0.89 | 0.82 | 0.82 | 0.81 | 1 |

### Figures

![AF by population (real data)](figures/af_forest.png)
![Reference-panel composition](figures/representation.png)
![CI coverage](figures/ci_coverage.png)
![False alarms](figures/false_alarms.png)

## 4. Dashboard error modes

How frequency disparities become dashboard errors. A genotype-aware tool needs a population AF only where it filters variants, estimates prevalence, or sets priors; each is evaluated against three reference-frequency *policies*: the calibration population's AF, the pooled all-population AF, and a GTEx-composition-weighted AF.

### E1 — Inclusion-threshold exclusion

Number of variants for which a rule *'include the variant iff the policy AF >= tau'* wrongly excludes it for at least one population whose AF is **supported** (CI lower bound) to be >= tau. Columns are tau.

| dataset | policy | 0.0001 | 0.0005 | 0.001 | 0.005 | 0.01 | 0.05 |
|---|---|---|---|---|---|---|---|
| gnomAD | calibration:nfe | 0 | 0 | 0 | 1 | 1 | 0 |
| gnomAD | gtex_weighted | 0 | 0 | 0 | 1 | 1 | 0 |
| gnomAD | pooled_all | 0 | 0 | 0 | 1 | 1 | 0 |
| synthetic_gnomad_like | calibration:nfe | 0 | 0 | 1 | 1 | 1 | 2 |
| synthetic_gnomad_like | gtex_weighted | 0 | 0 | 0 | 1 | 1 | 2 |
| synthetic_gnomad_like | pooled_all | 0 | 0 | 0 | 1 | 1 | 1 |
| synthetic_gtex_like | calibration:EUR_AMERICAN | 0 | 0 | 0 | 1 | 0 | 2 |
| synthetic_gtex_like | pooled_all | 0 | 0 | 0 | 1 | 0 | 1 |

### E2 — Prevalence-prediction error

Variants (per dataset and policy) where a population's actionable-genotype rate (`recessive`, Hardy-Weinberg) is materially under-predicted on the conservative CI comparison used by F7:

| dataset | policy | variants | variants_with_material_under_prediction |
|---|---|---|---|
| gnomAD | calibration:nfe | 1 | 1 |
| gnomAD | gtex_weighted | 1 | 1 |
| gnomAD | pooled_all | 1 | 1 |
| synthetic_gnomad_like | calibration:nfe | 10 | 5 |
| synthetic_gnomad_like | gtex_weighted | 10 | 6 |
| synthetic_gnomad_like | pooled_all | 10 | 6 |
| synthetic_gtex_like | calibration:EUR_AMERICAN | 10 | 3 |
| synthetic_gtex_like | pooled_all | 10 | 3 |

Real-data detail (primary policy):

| dataset | variant_id | worst_shortfall_population | worst shortfall /10k (point) | worst shortfall /10k (conservative) |
|---|---|---|---|---|
| gnomAD | CYP2C19_M1V_start_lost | asj | 2.61 | 2.17 |

### E3 — Pooled-AF masking

`pooled_over_dominant_af` near 1 means the pooled AF is essentially the dominant population's AF; `max_pop_af_over_pooled` is how many times higher the highest-AF group is than the pooled value a dashboard would display.

| dataset | variants | median_dominant_share | median_pooled_over_dominant_af | median_max_pop_af_over_pooled |
|---|---|---|---|---|
| gnomAD | 1 | 0.731 | 0.98 | 6.82 |
| synthetic_gnomad_like | 10 | 0.731 | 1.04 | 2 |
| synthetic_gtex_like | 10 | 0.853 | 1.04 | 3.1 |

### E4 — Crosswalk sensitivity

Range of the GTEx-weighted AF across 9 label-mapping assumptions (Asian American -> East / South / split; 0 / 20 / 30% European admixture assumed in African American donors). Shown for real datasets.

| dataset | variant_id | gtex_weighted_af_min | gtex_weighted_af_max | max_over_min |
|---|---|---|---|---|
| gnomAD | CYP2C19_M1V_start_lost | 0.00217 | 0.00225 | 1.03 |

### E5 — Decision stability (tau = 0.01)

Population x variant AF estimates classified by whether their 95% CI is entirely above tau (`include`), entirely below (`exclude`), or straddles it (`indeterminate` — the decision is not supported by the data):

| dataset | exclude | include | indeterminate |
|---|---|---|---|
| gnomAD | 9 | 1 | 0 |
| synthetic_gnomad_like | 38 | 60 | 2 |
| synthetic_gtex_like | 4 | 19 | 17 |

### E6 — Cross-dataset discordance

40 variant x harmonised-group comparisons; **1** significantly discordant after Bonferroni (a dataset effect beyond sampling noise).

| dataset_a | dataset_b | variant_id | group | af_a | af_b | n_a | n_b | p_bonferroni |
|---|---|---|---|---|---|---|---|---|
| synthetic_gnomad_like | synthetic_gtex_like | SYNTH_COMMON_EUR_HIGH | AFR | 0.1 | 0.175 | 75038 | 206 | 0.0155 |

## 5. Per-variant detail

### CYP2C19 — CYP2C19_M1V_start_lost  (gnomAD, real)

- **Classification:** `ACTIONABLE_DISPARITY`
- Naive max/min ratio: ∞ (0 observed copies in >= 1 group) (max asj, min ami); conservative lower bound: **62.2x** (asj vs fin)
- Chi-square: asymptotic p 0 (**invalid: min expected count 2.19**); Monte Carlo p 0.0002 (BH 0.0002); Cramér's V 0.04291
- Mean pairwise Hudson Fst: 0.008841
- Flags: F1=✓, F2=✓, F3=·, F4=✓, F5=✓, F6=·, F7=✓
- Populations below detection floor: ami;fin
- Falsely excluded at tau=0.01 under `calibration:nfe`: asj
- Documented dosing relevance (CPIC, see dosing.py): clopidogrel, voriconazole, proton pump inhibitors

| population | allele_count | allele_number | allele_frequency | wilson_lo | wilson_hi | below_detection_floor | or | or_ci_lo | or_ci_hi | fst_vs_calibration |
|---|---|---|---|---|---|---|---|---|---|---|
| afr | 37 | 75038 | 0.000493 | 0.000358 | 0.00068 | no | 0.204 | 0.148 | 0.281 | 0.0013 |
| ami | 0 | 912 | 0 | 0 | 0.00419 | yes | 0.223 | 0.014 | 3.57 | 0.00245 |
| amr | 227 | 60014 | 0.00378 | 0.00332 | 0.00431 | no | 1.55 | 1.36 | 1.78 | 0.000277 |
| asj | 483 | 29564 | 0.0163 | 0.015 | 0.0178 | no | 6.78 | 6.15 | 7.47 | 0.0103 |
| eas | 13 | 44858 | 0.00029 | 0.000169 | 0.000496 | no | 0.123 | 0.0719 | 0.209 | 0.0017 |
| fin | 4 | 63920 | 6.26e-05 | 2.43e-05 | 0.000161 | yes | 0.0287 | 0.0114 | 0.0724 | 0.00226 |
| mid | 6 | 5758 | 0.00104 | 0.000478 | 0.00227 | no | 0.461 | 0.213 | 0.995 | 0.000514 |
| nfe | 2886 | 1179586 | 0.00245 | 0.00236 | 0.00254 | no | 1 | 0.95 | 1.05 | 0 |
| remaining | 180 | 62454 | 0.00288 | 0.00249 | 0.00333 | no | 1.18 | 1.02 | 1.37 | 2.66e-05 |
| sas | 30 | 91026 | 0.00033 | 0.000231 | 0.00047 | no | 0.137 | 0.0956 | 0.195 | 0.00161 |

_synthetic_gnomad_like (synthetic): detail omitted; see tables/per_population.csv._

_synthetic_gtex_like (synthetic): detail omitted; see tables/per_population.csv._

## 6. Method validation (simulation; ground truth known)

Balding-Nichols simulation, 1000 replicates per cell, seed 42. Panels: gnomAD-like (allele numbers from the supplied gnomAD table) and GTEx-like (2 x v8 donors per group). 'Truth' = whether the TRUE max/min AF ratio is >= 2.

### 6.1 False-alarm rate when there is NO disparity (all groups share one AF)

Each cell is the fraction of replicates in which the method flagged a disparity although the true ratio is exactly 1. Nominal tests should sit near 0.05.

| panel | p0 | naive_ratio | interval_ratio_lb | chi2_asymptotic | chi2_montecarlo | hudson_fst |
|---|---|---|---|---|---|---|
| gnomad_like | 0.0005 | 1 | 0.001 | 0.08 | 0.065 | 0 |
| gnomad_like | 0.005 | 0.255 | 0 | 0.056 | 0.048 | 0 |
| gnomad_like | 0.05 | 0 | 0 | 0.052 | 0.041 | 0 |
| gnomad_like | 0.3 | 0 | 0 | 0.044 | 0.046 | 0 |
| gtex_like | 0.0005 | 0.573 | 0 | 0.028 | 0.027 | 0 |
| gtex_like | 0.005 | 1 | 0.004 | 0.128 | 0.04 | 0.005 |
| gtex_like | 0.05 | 0.827 | 0 | 0.063 | 0.043 | 0.033 |
| gtex_like | 0.3 | 0.279 | 0 | 0.05 | 0.045 | 0.081 |

Naive ratio under no disparity: fraction reported as infinite, and median finite ratio (truth = 1):

| panel | p0 | naive_ratio_infinite_rate | naive_ratio_median_inflation |
|---|---|---|---|
| gnomad_like | 0.0005 | 0.636 | 3.46 |
| gnomad_like | 0.005 | 0.013 | 1.61 |
| gnomad_like | 0.05 | 0 | 1.15 |
| gnomad_like | 0.3 | 0 | 1.05 |
| gtex_like | 0.0005 | 0.573 | n/a |
| gtex_like | 0.005 | 0.993 | 12.9 |
| gtex_like | 0.05 | 0.617 | 2.26 |
| gtex_like | 0.3 | 0.004 | 1.67 |

### 6.2 Sensitivity when populations truly differ (Fst = 0.01)

Fraction of replicates flagged when the TRUE max/min ratio is >= 2. (Fst is scored against the same ratio truth for comparability even though it answers a different question.)

| panel | p0 | naive_ratio | interval_ratio_lb | chi2_asymptotic | chi2_montecarlo | hudson_fst |
|---|---|---|---|---|---|---|
| gnomad_like | 0.0005 | 0.947 | 0.874 | 0.925 | 0.914 | 0 |
| gnomad_like | 0.005 | 1 | 1 | 1 | 1 | 0 |
| gnomad_like | 0.05 | 0.999 | 0.954 | 1 | 1 | 0 |
| gnomad_like | 0.3 | 0.955 | 0.424 | 1 | 1 | 0 |
| gtex_like | 0.0005 | 0.193 | 0.002 | 0.037 | 0.024 | 0.001 |
| gtex_like | 0.005 | 0.877 | 0.0272 | 0.263 | 0.174 | 0.00403 |
| gtex_like | 0.05 | 0.949 | 0.0202 | 0.397 | 0.367 | 0.102 |
| gtex_like | 0.3 | 0.917 | 0 | 0.833 | 0.833 | 0.417 |

### 6.3 Sensitivity when populations truly differ (Fst = 0.05)

Fraction of replicates flagged when the TRUE max/min ratio is >= 2. (Fst is scored against the same ratio truth for comparability even though it answers a different question.)

| panel | p0 | naive_ratio | interval_ratio_lb | chi2_asymptotic | chi2_montecarlo | hudson_fst |
|---|---|---|---|---|---|---|
| gnomad_like | 0.0005 | 0.532 | 0.425 | 0.505 | 0.475 | 0.023 |
| gnomad_like | 0.005 | 1 | 0.997 | 0.999 | 0.999 | 0.14 |
| gnomad_like | 0.05 | 1 | 1 | 1 | 1 | 0.365 |
| gnomad_like | 0.3 | 0.998 | 0.95 | 1 | 1 | 0.45 |
| gtex_like | 0.0005 | 0.083 | 0.014 | 0.04 | 0.035 | 0.012 |
| gtex_like | 0.005 | 0.57 | 0.086 | 0.263 | 0.243 | 0.061 |
| gtex_like | 0.05 | 0.984 | 0.269 | 0.699 | 0.666 | 0.31 |
| gtex_like | 0.3 | 0.89 | 0.119 | 0.861 | 0.847 | 0.548 |

### 6.4 Exact coverage of nominal-95% intervals

Enumerated from the binomial pmf (no Monte Carlo error). 'bootstrap_plugin' is the analytic limit of `robustness.bootstrap_frequency_ci`; it is undefined (NaN) at 0 copies, counted here as a miss.

| n_alleles | true_af | bootstrap_plugin | clopper_pearson | wald | wilson |
|---|---|---|---|---|---|
| 200 | 0.0001 | 0.0198 | 0.98 | 0.0198 | 0.98 |
| 200 | 0.0005 | 0.0952 | 0.995 | 0.0952 | 0.905 |
| 200 | 0.002 | 0.329 | 0.992 | 0.33 | 0.939 |
| 200 | 0.01 | 0.865 | 0.984 | 0.865 | 0.948 |
| 200 | 0.05 | 0.968 | 0.967 | 0.926 | 0.967 |
| 200 | 0.2 | 0.956 | 0.958 | 0.941 | 0.958 |
| 912 | 0.0001 | 0.0872 | 0.996 | 0.0872 | 0.913 |
| 912 | 0.0005 | 0.365 | 0.989 | 0.366 | 0.923 |
| 912 | 0.002 | 0.828 | 0.989 | 0.836 | 0.962 |
| 912 | 0.01 | 0.944 | 0.957 | 0.944 | 0.957 |
| 912 | 0.05 | 0.951 | 0.96 | 0.944 | 0.952 |
| 912 | 0.2 | 0.952 | 0.953 | 0.952 | 0.953 |
| 5,758 | 0.0001 | 0.435 | 0.979 | 0.437 | 0.979 |
| 5,758 | 0.0005 | 0.934 | 0.991 | 0.941 | 0.972 |
| 5,758 | 0.002 | 0.926 | 0.975 | 0.933 | 0.963 |
| 5,758 | 0.01 | 0.942 | 0.96 | 0.947 | 0.953 |
| 5,758 | 0.05 | 0.95 | 0.954 | 0.949 | 0.951 |
| 5,758 | 0.2 | 0.95 | 0.952 | 0.95 | 0.95 |
| 29,564 | 0.0001 | 0.937 | 0.989 | 0.945 | 0.969 |
| 29,564 | 0.0005 | 0.941 | 0.963 | 0.949 | 0.951 |
| 29,564 | 0.002 | 0.952 | 0.956 | 0.952 | 0.95 |
| 29,564 | 0.01 | 0.949 | 0.953 | 0.952 | 0.95 |
| 29,564 | 0.05 | 0.95 | 0.952 | 0.95 | 0.95 |
| 29,564 | 0.2 | 0.95 | 0.951 | 0.949 | 0.949 |
| 1,179,586 | 0.0001 | 0.952 | 0.957 | 0.949 | 0.953 |
| 1,179,586 | 0.0005 | 0.949 | 0.952 | 0.949 | 0.95 |
| 1,179,586 | 0.002 | 0.951 | 0.951 | 0.951 | 0.95 |
| 1,179,586 | 0.01 | 0.95 | 0.95 | 0.95 | 0.95 |
| 1,179,586 | 0.05 | 0.95 | 0.95 | 0.95 | 0.95 |
| 1,179,586 | 0.2 | 0.95 | 0.95 | 0.95 | 0.95 |

### 6.5 Why Fst and the ratio disagree for rare alleles

Population-level two-group Fst at a fixed frequency ratio:

| low_af | ratio | high_af | population_fst |
|---|---|---|---|
| 0.0001 | 2 | 0.0002 | 3.33e-05 |
| 0.0001 | 10 | 0.001 | 0.000736 |
| 0.001 | 2 | 0.002 | 0.000334 |
| 0.001 | 10 | 0.01 | 0.00738 |
| 0.01 | 2 | 0.02 | 0.00338 |
| 0.01 | 10 | 0.1 | 0.075 |
| 0.1 | 2 | 0.2 | 0.0385 |
| 0.1 | 10 | 1 | 0.9 |
| 0.25 | 2 | 0.5 | 0.125 |
| 0.25 | 10 | 1 | 0.75 |

## 7. Limitations

- Hardy-Weinberg equilibrium is assumed when converting allele frequency to genotype rates; admixed or consanguineous populations violate it.
- Analyses are per single variant. Real pharmacogenomic phenotypes combine star alleles, copy-number variation, and (for CYP2D6) structural variants that gnomAD short-read frequencies do not capture.
- tau (the inclusion threshold), the policies, and the F-flag thresholds are parameters of THIS framework, not properties of any specific commercial or clinical dashboard. Sweep them.
- gnomAD ancestry groups are inferred genetic-ancestry clusters; GTEx groups are self-identified race. The crosswalk between them is lossy (see E4), and neither is a biological category.
- GTEx genotypes are controlled-access (dbGaP). Unless an ancestry-stratified GTEx table is supplied, GTEx enters only through its published donor composition (the 'gtex_weighted' policy).
- Catch-all groups (gnomAD 'remaining', GTEx 'other/unreported') are heterogeneous by construction; their frequencies are hard to interpret and GTEx's 16-allele 'other' bin alone makes most variants 'underpowered' (F4).
- The CPIC gene-drug table in dosing.py is a small illustrative subset; verify before clinical use.
- This is a research evaluation framework, not a clinical decision-support tool.
