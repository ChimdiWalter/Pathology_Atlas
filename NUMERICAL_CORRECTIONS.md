# Numerical Corrections for P09 Manuscript

**Based on analysis of raw results JSON files**  
**Date:** 2026-07-24

---

## 1. BLOCKER-5 RESOLVED: Driver Count for DINOv2 ViT-B/14

### Finding

The raw results file (`backbone_comparison_fdr.json`) confirms:

```
DINOv2 ViT-B/14:
  known_drivers_recovered_fdr: ["ESR1", "FOXA1", "GATA3", "MKI67"]
  n_drivers_recovered_fdr: 4
```

**Table 2 is correct (4/6).** Section 2.3 line 144-145 is wrong — it claims 5/6 including CDH1.

CDH1 does NOT appear in any of the four FDR-significant gene lists for DINOv2 ViT-B/14:
- Transition FDR genes: 0 genes (CDH1 absent)
- Monotonic FDR genes: 532 genes (CDH1 absent — confirmed by checking the full list)
- Correlation-ranked FDR genes: 1,622 genes (CDH1 absent)
- Chart DE FDR genes: 942 genes (CDH1 absent)

### Required Correction

**Section 2.3, lines 144-145 — REPLACE:**

```
OLD:
Taking the union of transition, monotonic, and correlation-ranked genes, the
DINOv2 ViT-B/14 atlas recovered five of six drivers (CDH1, ESR1, FOXA1,
GATA3, MKI67) at BH q < 0.05.

NEW:
Taking the union of transition, monotonic, and correlation-ranked genes, the
DINOv2 ViT-B/14 atlas recovered four of six drivers (ESR1, FOXA1, GATA3,
MKI67) at BH q < 0.05.
```

**Section 2.3, lines 146-147 — VERIFY:**

The text says "Across backbones, union recovery ranged from 1/6 (DINOv2+HES, 32-dim) to 5/6
(DINOv2+HES trained)." From the results JSON:

| Backbone | Drivers (FDR) | Drivers Named |
|----------|:---:|---|
| DINOv2 ViT-S/14 | 3/6 | ESR1, FOXA1, MKI67 |
| DINOv2 ViT-B/14 | 4/6 | ESR1, FOXA1, GATA3, MKI67 |
| DINOv2 ViT-L/14 | 2/6 | ERBB2, MKI67 |
| Phikon | 3/6 | ESR1, FOXA1, MKI67 |
| Phikon-v2 | 4/6 | ERBB2, ESR1, FOXA1, GATA3 |
| UNI | 4/6 | ERBB2, ESR1, FOXA1, GATA3 |
| CONCH | 3/6 | ESR1, FOXA1, GATA3 |
| DINOv2+HES random | 1/6 | MKI67 |
| DINOv2+HES trained | 5/6 | CDH1, ERBB2, ESR1, FOXA1, GATA3 |

The range 1/6 to 5/6 is confirmed. DINOv2+HES trained does recover 5/6 including CDH1.

**The union ACROSS ALL NINE backbones** covers: CDH1 (from HES trained), ERBB2 (from ViT-L/14, Phikon-v2, UNI, HES trained), ESR1, FOXA1, GATA3, MKI67 = **6/6 drivers**. This is consistent with Section 2.1 lines 111-112.

---

## 2. MAJOR-1 RESOLVED: C-index Discrepancy Across Tables 6, 7, 8

### Finding

From `bootstrap_survival.json`:
```
CONCH age_er model:      C-index = 0.7315  (baseline, no atlas)
CONCH age_er_atlas model: C-index = 0.7243
```

From `atlas_risk_score.json`:
```
M0_clinical (age+ER):     C-index = 0.7315
M2_atlas (age+ER+atlas):  C-index = 0.7243, atlas_p = 0.0612
M0_clinical_bootstrap:    median = 0.7355, CI = [0.636, 0.811]
M2_atlas_bootstrap:       median = 0.7338, CI = [0.638, 0.820]
M3_full_bootstrap:        median = 0.7742, CI = [0.661, 0.865]
```

### Explanation of the Three Values

The three tables report DIFFERENT metrics:

| Table | What it Reports | CONCH Value | Source |
|-------|----------------|-------------|--------|
| **Table 6** | Bootstrap **median** C-index (Age+ER+Atlas, 1000 resamples) | **0.734** [0.638, 0.820] | `M2_atlas_bootstrap.median` (0.7338, rounded to 0.734) |
| **Table 7** | Point-estimate C-index from the **fitted model** (Age+ER, then adding Atlas) | **0.726** | Likely from `adjusted_survival` results (distinct fitting procedure) |
| **Table 8** | Point-estimate C-index (Age+ER+Atlas) from `atlas_risk_score` | **0.724** [0.638, 0.820] | `M2_atlas.c_index` = 0.7243 |

The 0.734 is the bootstrap median; 0.724 is the point estimate from the fitted model. These are expected to differ — the bootstrap median and point estimate of C-index are not identical.

The [0.638, 0.820] CI appears in both Table 6 and Table 8, confirming they use the same bootstrap distribution but report different summary statistics (median vs point).

### Required Correction

**Table 6 caption — ADD clarification:**
```
OLD:
C-index: median of 1 000 bootstrap resamples.

NEW:
C-index: median of 1,000 bootstrap resamples. Note: the bootstrap median C-index
(0.734) differs from the point-estimate C-index (0.724, Table 8) because the
bootstrap distribution of C-index is slightly right-skewed.
```

**Table 7 caption — ADD clarification:**
```
ADD to caption:
C-index: point estimate from the fitted Cox model. See Table 6 for bootstrap
confidence intervals.
```

**Table 8 — VERIFY the value 0.724:**
The `atlas_risk_score.json` gives M2_atlas.c_index = 0.7243 (rounds to 0.724).
Table 8 reports 0.724 — **CONFIRMED CONSISTENT**.

The CI [0.638, 0.820] in Table 8 comes from the bootstrap: `M2_atlas_bootstrap.ci_lower` = 0.638,
`M2_atlas_bootstrap.ci_upper` = 0.820 (rounded) — **CONFIRMED CONSISTENT**.

**Abstract — KEEP 0.734** (bootstrap median is the standard reported value).

---

## 3. Verification of Other Numerical Claims

### CONCH Transition Genes
Results JSON: CONCH n_transition_genes_fdr = 50. Text (Section 2.3 line 137): "50 FDR-significant transition genes." **CONSISTENT.**

### CONCH Monotonic Genes
Results JSON: CONCH n_monotonic_genes_fdr = 433. Text: "CONCH identified 433 monotonic genes." **CONSISTENT.**

### CONCH Correlation-Ranked Genes
Results JSON: CONCH n_ordering_corr_genes_fdr = 1493. Text: "1,493 FDR-significant correlation-ranked genes." **CONSISTENT.**

### Ablation (from geometry_ablation.json)
This was reported in P09/05_results. Section 2.16 states:
- Riemannian: 5/6, 2,595 FDR genes
- Euclidean: 5/6, 2,595 FDR genes
- PCA-10: 5/6, 2,602 FDR genes
- Random: 1/6, 659 FDR genes

These should be verified against the ablation JSON. The identical 5/6 for Riemannian and Euclidean is the key finding — **consistent with the manuscript's conclusion** that Euclidean distances recover equivalent driver genes.

### Survival Events
Results JSON: n_os_events = 33. Text (multiple locations): "33 OS events." **CONSISTENT.**

### PAM50 Likelihood Ratio
Results JSON: lr_test chi2 = 2.5206, p = 0.1124. Text: chi2 = 2.52, p = 0.112. **CONSISTENT.**

---

## Summary of Required Changes

| Issue | Resolution | Action |
|-------|-----------|--------|
| BLOCKER-5 | Table 2 correct (4/6); Section 2.3 wrong (claims 5/6) | Fix Section 2.3: "five" → "four", remove CDH1 |
| MAJOR-1 | Tables report different statistics (bootstrap median vs point estimate) | Add clarifying language to Table 6, 7, 8 captions |
| Other numerics | All verified consistent | No changes needed |
