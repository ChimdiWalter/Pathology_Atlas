# Preprint-Readiness Audit

**Manuscript:** Geometric Decoding of Pathology Foundation Models Reveals Morphology-Encoded Gene Programmes in Breast Cancer

**Author:** Chimdi Walter Ndubuisi, Dept of Electrical Engineering & Computer Science, University of Missouri-Columbia

**Audit date:** 2026-07-24

**Manuscript stats:** 34 pages, 11 tables (Tables 1--11), 7 main figures (Figures 1--7), ~24 references, Supplementary Information listing 6 supplementary tables (S1--S6) and 5 supplementary figures (S1--S5)

---

## Part I: Critical Issues Blocking Preprint Submission

Issues are ranked by severity: **BLOCKER** (must fix before upload), **MAJOR** (strongly recommended before upload), and **MODERATE** (fix before or immediately after upload).

---

### BLOCKER-1. Author Block Is a Placeholder

**Location:** Title page (p. 1, line 2)

**Current text:** `Author List^1`

**Problem:** bioRxiv requires real author names. The current placeholder will cause desk rejection or appear unprofessional if the preprint goes live. Because this is a sole-author manuscript, the fix is straightforward.

**Required action:** Replace with the author's full name and affiliation. See Part III, Replacement R-1.

---

### BLOCKER-2. Author Contributions Section Is a Placeholder

**Location:** p. 21, Author Contributions

**Current text:** `Author contributions will be finalised prior to publication.`

**Problem:** A placeholder contributions statement signals an incomplete manuscript. For a sole-author preprint, the CRediT statement is simple but must be present.

**Required action:** Replace with a complete CRediT-format sole-author statement. See Part III, Replacement R-4.

---

### BLOCKER-3. Data and Code Availability Use "Upon Publication" Language

**Location:** p. 21, Data Availability and Code Availability

**Current text (Data):** `Pre-computed patient-level embeddings and atlas results will be deposited on Zenodo upon publication.`

**Current text (Code):** `All source code... will be made available on GitHub and archived on Zenodo upon publication.`

**Problem:** bioRxiv preprints are publications. Readers and reviewers expect access to code and data at the time of the preprint, or at minimum a clear link to where they will appear. "Upon publication" is ambiguous -- it could mean upon journal acceptance, which defeats the purpose of open preprinting. Additionally, the Introduction (p. 3, line 93) states in the present tense: "We release all code, pre-computed embeddings, and a reproducibility capsule" -- directly contradicting the future-tense availability statements.

**Required action:**
- Either deposit code and data now and replace the availability sections with live URLs (preferred), or
- Change the language to give a concrete timeline (e.g., "will be deposited on Zenodo concurrent with this preprint") and fix line 93 to future tense ("will release").
- See Part III, Replacements R-5 and R-6.

---

### BLOCKER-4. Null-Model Naming Inconsistency Between Figure 5 and Text

**Location:** Figure 5 caption (p. 28) vs. Section 2.9 (p. 8) and Section 4.9 (p. 20)

**Problem:** The five null models are given different names in Figure 5 versus the running text:

| Text (Section 2.9 / 4.9 / Abstract) | Figure 5 label |
|---|---|
| Shuffled linkage | Permuted expression |
| Random embeddings | Random embeddings |
| Permuted charts | Shuffled patients |
| Rewired graph | Rewired graph |
| Random pathways | Random gene sets |

Three of five names disagree. A reader cross-referencing Figure 5 against Section 2.9 cannot determine which null is which without guessing.

**Required action:** Harmonize all names. Choose one canonical set of names and use it everywhere: abstract (line 31), Section 2.9 (p. 8), Section 4.9 (p. 20), Figure 5 caption and axis labels, and Table 5. Recommended: use the text names (Shuffled linkage, Random embeddings, Permuted charts, Rewired graph, Random pathways) as they are more descriptively precise, and update Figure 5 to match.

---

### BLOCKER-5. Driver-Count Inconsistency: Table 2 vs. Section 2.3

**Location:** Table 2 (p. 23) vs. Section 2.3 (p. 4, lines 144--145)

**Problem:** Section 2.3 states:

> "Taking the union of transition, monotonic, and correlation-ranked genes, the DINOv2 ViT-B/14 atlas recovered five of six drivers (CDH1, ESR1, FOXA1, GATA3, MKI67) at BH q < 0.05."

But Table 2 reports **Drivers = 4/6** for DINOv2 ViT-B/14. The "Drivers" column in Table 2 counts drivers from the union of all four FDR modes (Trans + Mono + Corr + ChDE). Since DINOv2 ViT-B/14 has Trans = 0, the union of Trans + Mono + Corr = union of Mono + Corr. For this union to yield 5/6 including CDH1, CDH1 must be FDR-significant in either the monotonic or correlation-ranked list. But if so, the Table 2 "Drivers" column (which adds ChDE to that same union) should report >= 5/6, not 4/6.

This is a genuine numerical contradiction:
- If the text is correct (5/6 from union of three modes), Table 2 must show >= 5/6.
- If Table 2 is correct (4/6), the text overcounts by one driver.

Additionally, Section 2.1 (p. 3, lines 106--108) states: "Four of six canonical breast-cancer drivers (ESR1, FOXA1, GATA3, MKI67) were recovered at FDR significance using the default single-resolution configuration." This agrees with Table 2's 4/6 but contradicts Section 2.3's 5/6.

**Required action:** ~~AUTHOR VERIFICATION REQUIRED.~~ **RESOLVED (2026-07-24).**

Verified from `backbone_comparison_fdr.json`: DINOv2 ViT-B/14 recovers **4/6 drivers** (ESR1, FOXA1, GATA3, MKI67). CDH1 is absent from all four FDR gene lists. **Table 2 is correct; Section 2.3 must be fixed.**

Fix Section 2.3 line 144--145: change "five" to "four" and remove CDH1 from the parenthetical list. See `NUMERICAL_CORRECTIONS.md` for the exact replacement text.

---

### BLOCKER-6. "Supplementary Table 10" Does Not Exist

**Location:** Section 2.6 (p. 7, line 227)

**Current text:** `Full results for additional backbones are reported in Supplementary Table 10.`

**Problem:** The Supplementary Information (p. 34) lists only Tables S1--S6. There is no Supplementary Table 10. However, main-text Table 10 (p. 31) is titled "Additional backbone evaluation (Virchow, CHIEF, UNI-v2)" and matches the referenced content exactly. The word "Supplementary" is erroneous.

**Required action:** Change "Supplementary Table 10" to "Table 10". See Part III, Replacement R-7.

---

### BLOCKER-7. Missing "Supplementary Note" from SI Listing

**Location:** Discussion (p. 14, lines 488--489) vs. Supplementary Information (p. 34)

**Current text (Discussion):** `...synthetic-manifold validation shows correct sign discrimination but limited quantitative accuracy (Supplementary Note).`

**Problem:** The Supplementary Information section lists Tables S1--S6 and Figures S1--S5 but does NOT list any "Supplementary Note." The cross-reference is dangling.

**Required action:** ~~Either write the content or remove the cross-reference.~~ **RESOLVED (2026-07-24).**

The Supplementary Note has been written based on the curvature validation results in `P09/05_results/curvature_validation.json`. See `results/supplementary/SUPPLEMENTARY_NOTE_curvature_validation.md`. Key findings: the estimator correctly discriminates curvature sign (positive/negative/zero) but has limited quantitative accuracy and is scale-invariant by construction. Add this to the SI listing and include it in the supplementary PDF.

---

### MAJOR-1. C-index Discrepancy Across Tables 6, 7, and 8

**Location:** Table 6 (p. 29), Table 7 (p. 29), Table 8 (p. 30)

**Problem:** Three tables report C-index values for the CONCH backbone's multivariable survival model (Cox PH with PC1 + age + ER status), but the values do not agree:

| Table | Description | CONCH C-index |
|---|---|---|
| Table 6 | Bootstrap survival, multivariable Cox PH (PC1 + age + ER) | **0.734** [0.638, 0.820] |
| Table 7 | Adjusted survival, multivariable Cox PH (age + ER) | **0.726** |
| Table 8 | Model comparison, Age + ER + Atlas | **0.724** [0.638, 0.820] |

Tables 6 and 8 report the same CI bounds [0.638, 0.820] but different point estimates (0.734 vs. 0.724). Table 7 gives yet a third value (0.726). If these are the same model specification, they should report the same C-index. If they are different models (e.g., Table 6 uses bootstrap median, Table 7 uses point estimate, Table 8 uses a different covariate set), the captions need to make this explicit.

The abstract (line 34--35) reports 0.734, matching Table 6.

**Required action:** ~~AUTHOR VERIFICATION REQUIRED.~~ **RESOLVED (2026-07-24).**

Verified from `bootstrap_survival.json` and `atlas_risk_score.json`:
- Table 6 reports the **bootstrap median** C-index (0.7338, rounded to 0.734)
- Table 8 reports the **point-estimate** C-index (0.7243, rounded to 0.724)
- Both share the same bootstrap CI [0.638, 0.820]
- Table 7 reports a point estimate from a separate fitting procedure (0.726)

These are different summary statistics of the same model, not a data error. Add clarifying language to each table caption. See `NUMERICAL_CORRECTIONS.md` for exact wording.

---

### MAJOR-2. Present-Tense "We Release" for Unreleased Artifacts

**Location:** Introduction (p. 3, line 93)

**Current text:** `We release all code, pre-computed embeddings, and a reproducibility capsule.`

**Problem:** The Data and Code Availability sections (p. 21) state that code and data "will be made available... upon publication." This future-tense phrasing contradicts the present-tense "We release" in the Introduction. At preprint time, if the code and data are not yet deposited, the present tense is factually incorrect.

**Required action:**
- If depositing before preprint upload: keep the present tense and add URLs to the availability sections.
- If not depositing yet: change to future tense. See Part III, Replacement R-8.

---

### MAJOR-3. Possibly Uncited Reference: Wang et al. 2024b (MRPT)

**Location:** Reference list (p. 33, line 805)

**Problem:** The reference list includes a second Wang et al. entry for multi-resolution pathology transformers (MRPT). However, in the Introduction (p. 2, line 58), the text mentions "multi-resolution pathology transformers (MRPT/HIPT)" but only cites Chen et al., 2022a (HIPT). No explicit "(Wang et al., 2024b)" citation appears in the manuscript body.

If the reference is genuinely uncited, it should be either cited at the appropriate location or removed from the reference list.

**Required action:** AUTHOR VERIFICATION REQUIRED. Search the manuscript for any "(Wang et al., 2024b)" or "(Wang, X., et al., 2024)" citation. If absent, either add the citation at line 58 where MRPT is mentioned, or remove the reference.

---

### MAJOR-4. Backbone Count Discrepancy in Dimensionality Analysis

**Location:** Section 4.16 / dimensionality analysis (p. 20, line 713)

**Problem:** The manuscript consistently refers to "nine backbones" (abstract, introduction, results). Table 2 lists exactly 9 backbone rows. However, the dimensionality analysis text (line 713) mentions "eight backbones (four frozen: DINOv2 ViT-B/14, CONCH, Phikon, UNI; four learned: JEPA, attention MIL, HES random, HES trained)." This introduces two models (JEPA, attention MIL) that do not appear in Table 2's nine backbones.

This raises questions:
- Are JEPA and attention MIL among the nine core backbones under different names?
- Is the dimensionality analysis performed on a different backbone set than the main analyses?
- If so, this must be stated explicitly to avoid confusion.

**Required action:** AUTHOR VERIFICATION REQUIRED. Clarify whether the dimensionality analysis uses the same nine backbones as the rest of the manuscript or a different set. If different, add a sentence explaining the discrepancy.

---

### MODERATE-1. Null-Model p-value Rounding Inconsistency

**Location:** Abstract (p. 1, line 31) vs. Section 2.9 (p. 8)

**Problem:** The abstract states "p <= 0.0099 for all five nulls." Section 2.9 reports p-values for individual nulls and gives "rewired graph" as p = 0.010. The permutation formula (b+1)/(B+1) with B = 100 yields a minimum p = 1/101 = 0.00990099..., which rounds to 0.0099 at four decimal places or 0.010 at three.

The abstract's blanket "p <= 0.0099" technically fails for the rewired graph if its reported value is 0.010 (which rounds up). This is a rounding presentation issue, not a substantive error, but it creates a surface inconsistency.

**Required action:** Either:
1. Report all p-values to four decimal places consistently (0.0099), OR
2. Change the abstract to "p <= 0.01 for all five nulls" to accommodate the rounding.

---

### MODERATE-2. Abstract's Parenthetical "CDH1 in Top 3.6%" Is the Best-Case Driver Rank

**Location:** Abstract (p. 1, lines 25--26)

**Current text (approximate):** `...though at modest rank enrichment (AUDEC 1.2x random baseline; CDH1 in top 3.6% of ranked genes).`

**Problem:** CDH1 at rank 180/5,000 (top 3.6%) is the BEST-ranked driver. Other drivers rank much lower -- e.g., ESR1 at rank 1,473/5,000 (top 29.5%) per Section 2.3. Reporting only the best rank in the abstract, without indicating it is the best case, could give readers an overly optimistic impression of driver enrichment.

**Required action:** Either:
1. Add "best-case" qualifier: "(AUDEC 1.2x; best-ranked driver CDH1 in top 3.6%)", OR
2. Report the median driver rank instead, OR
3. Remove the specific rank and keep only AUDEC: "(AUDEC 1.2x random baseline)".

---

### MODERATE-3. Supplementary Information Listing Completeness

**Location:** Supplementary Information (p. 34)

**Problem:** The SI listing enumerates Tables S1--S6 and Figures S1--S5. A full cross-reference check is needed to confirm:
1. Every supplementary item cited in the main text is listed.
2. Every listed item is cited in the main text.
3. The "Supplementary Note" cited in the Discussion (BLOCKER-7) is addressed.

Known supplementary cross-references in main text:
- Supplementary Table S1 (line 393, Section 2.14) -- listed
- Supplementary Figure S1 (Figure 4 caption, p. 25) -- listed
- Supplementary Note (Discussion, line 488) -- NOT listed (see BLOCKER-7)
- "Supplementary Table 10" (line 227) -- erroneous; should be Table 10 (see BLOCKER-6)

**Required action:** Complete a full cross-reference sweep before submission. Ensure every "Supplementary X" citation in the text has a matching entry in the SI listing.

---

### MODERATE-4. Introduction Driver-Count Phrasing Ambiguity

**Location:** Introduction (p. 3, lines 91--93)

**Current text:** `...recovers four to six FDR-significant breast-cancer driver genes...`

**Problem:** "Four to six" refers to variation across configurations and backbones, but this is not stated explicitly. A reader might interpret it as uncertainty about the result. The Introduction should specify what varies (e.g., "four to six depending on backbone and resolution").

**Required action:** Add a brief qualifier. See Part III, Replacement R-9.

---

## Part II: Numerical Consistency Audit

### II-A. Driver-Recovery Cross-Reference Table

The following table compiles every claim about driver-gene recovery (out of the six canonical breast-cancer drivers: ESR1, FOXA1, GATA3, CDH1, MKI67, ERBB2) made across the manuscript. Discrepancies are flagged.

| Location | Backbone / Config | Modes Included | Drivers Claimed | Drivers Named | Consistent? |
|---|---|---|---|---|---|
| Abstract (line 23) | Unspecified (general) | FDR-significant | "FDR-significant drivers" | ESR1, FOXA1, GATA3, CDH1, MKI67, ERBB2 | -- (general claim) |
| Section 2.1 (line 106--108) | DINOv2 ViT-B/14, single-res default | Mono + Corr + ChDE | **4/6** | ESR1, FOXA1, GATA3, MKI67 | Agrees with Table 2 |
| Section 2.1 (line 111--112) | All nine backbones, union | All modes | **6/6** | ESR1, ERBB2, CDH1, FOXA1, GATA3, MKI67 | Agrees with Table 2 union row |
| Section 2.2 (p. 4) | DINOv2 ViT-B/14, cellular | Multi-res | **5/6** | Missing CDH1 | -- (Table 1 needed for check) |
| Section 2.2 (p. 4) | DINOv2 ViT-B/14, mesoscale | Multi-res | **6/6** | All six | -- |
| Section 2.2 (p. 4) | DINOv2 ViT-B/14, tissue | Multi-res | **6/6** | All six | -- |
| Section 2.2 (p. 4) | DINOv2 ViT-B/14, fused | Multi-res | **6/6** | All six | -- |
| **Section 2.3 (line 144--145)** | **DINOv2 ViT-B/14** | **Trans + Mono + Corr (union of 3)** | **5/6** | **CDH1, ESR1, FOXA1, GATA3, MKI67** | **CONFLICTS with Table 2 (4/6) and Section 2.1 (4/6)** |
| Section 2.3 (line 149) | DINOv2 ViT-B/14 | Including curvature hotspot DE | 6/6 (implied) | -- | Requires Section 2.5 to supply ERBB2 |
| Section 2.5 (p. 6) | Chart DE analysis | Chart DE | **6/6** | All six | Standalone chart DE analysis |
| Table 2 | DINOv2 ViT-B/14 | Union of Trans+Mono+Corr+ChDE | **4/6** | Not listed | **CONFLICTS with Section 2.3 (5/6)** |
| Table 2 | CONCH | Union of all modes | (check table) | -- | -- |
| Table 2 | Union across all 9 backbones | All modes | **6/6** | -- | Consistent with Section 2.1 |
| Section 2.6 (p. 7) | DINOv2+HES trained | -- | **5/6** | -- | -- |
| Section 2.6 (p. 7) | DINOv2 ViT-B/14 | -- | **4/6** | -- | Consistent with Table 2 |
| Section 2.6 (p. 7) | Virchow | Additional backbone | **3/6** | -- | Table 10 needed for check |
| Section 2.6 (p. 7) | UNI-v2 | Additional backbone | **0/6** tier-1 | PGR in extended set | -- |
| Section 2.14 (p. 11) | Split validation | Discovery/held-out | 5/6, 6/6, 3/6 across splits | ESR1, FOXA1, GATA3 in all 3 | -- |
| Section 2.15 (p. 12) | CPTAC (n=133) | Nominal significance | **4/6** replicated | ERBB2, ESR1, FOXA1, GATA3 | -- |
| Section 2.16 (p. 12) | Ablation: Riemannian | -- | **5/6** | -- | -- |
| Section 2.16 (p. 12) | Ablation: Euclidean | -- | **5/6** | -- | Consistent with Contribution #3 |
| Section 2.16 (p. 12) | Ablation: PCA-10 | -- | **5/6** | -- | -- |
| Section 2.16 (p. 12) | Ablation: Random | -- | **1/6** | -- | -- |
| Section 2.16 (p. 12) | Ablation: DINOv2 ViT-S/14 (384-d) | -- | **6/6** | -- | -- |
| Introduction (line 91--93) | General | -- | **4--6** | -- | Range matches extremes |

### Critical Finding

The **Section 2.3 / Table 2 discrepancy** for DINOv2 ViT-B/14 is the most consequential numerical inconsistency. The logical chain is:

1. Table 2 lists DINOv2 ViT-B/14 Trans = 0 FDR genes.
2. Section 2.3 claims the union of Trans + Mono + Corr yields 5/6 drivers including CDH1.
3. Since Trans = 0, union of Trans + Mono + Corr = union of Mono + Corr.
4. For CDH1 to appear in this union, it must be FDR-significant in either Mono or Corr.
5. If CDH1 is in Mono or Corr, the Table 2 "Drivers" column (union of all four modes) must be >= 5/6.
6. Table 2 reports Drivers = 4/6.
7. Therefore either (a) the text is wrong about 5/6, or (b) Table 2 is wrong about 4/6.

**RESOLVED (2026-07-24):** Verified from `backbone_comparison_fdr.json` — Table 2 is correct (4/6). Section 2.3 must be corrected.

---

### II-B. Survival-Analysis Consistency Table

| Metric | Abstract | Table 6 | Table 7 | Table 8 | Section 2.11 | Consistent? |
|---|---|---|---|---|---|---|
| CONCH C-index | 0.734 [0.638, 0.820] | 0.734 [0.638, 0.820] | 0.726 | 0.724 [0.638, 0.820] | 0.734 [0.638, 0.820] | **NO** -- three different point estimates |
| CONCH univariable HR | -- | -- | 0.19 (p=0.032) | -- | 0.19 (p=0.032) | YES |
| CONCH multivariable HR | -- | -- | 0.21 (p=0.050) | -- | 0.21 (p=0.050) | YES |
| OS events | -- | -- | 33 | -- | 33 | YES |
| CONCH KM p | -- | -- | 0.009 | -- | -- | -- |
| PAM50 CONCH chi-sq | -- | -- | -- | 2.52 (p=0.112) | 2.52 (p=0.112) | YES |

---

### II-C. Null-Model Consistency Table

| Null Model | Section 2.9 Mean Drivers | Section 2.9 p-value | Abstract p-value | Figure 5 Name | Consistent Name? | Consistent p? |
|---|---|---|---|---|---|---|
| Shuffled linkage | 0.37 +/- 0.73 | p < 0.01 | p <= 0.0099 | Permuted expression | **NO** | Marginal |
| Random embeddings | 0.58 +/- 0.79 | p < 0.01 | p <= 0.0099 | Random embeddings | YES | Marginal |
| Permuted charts | 1.48 +/- 1.24 | p < 0.01 | p <= 0.0099 | Shuffled patients | **NO** | Marginal |
| Rewired graph | 1.79 +/- 1.49 | **p = 0.01** | **p <= 0.0099** | Rewired graph | YES | **NO** (0.01 vs 0.0099) |
| Random pathways | 1.21 +/- 0.91 | p < 0.01 | p <= 0.0099 | Random gene sets | **NO** | Marginal |

---

### II-D. FDR Gene-Count Consistency

| Source | DINOv2 ViT-B/14 FDR Genes | Consistent? |
|---|---|---|
| Section 2.1 (line 107) | "2,411 total genes across all discovery modes" | Requires union of Mono(532) + Corr(1,622) + ChDE(942) |
| Table 2 | Trans=0, Mono=532, Corr=1,622, ChDE=942 | Sum = 3,096; union <= 3,096 |
| Computed union bound | <= 2,411 if overlaps total 685 | Plausible but unverifiable without raw data |

The stated 2,411 is plausible given overlaps between modes but cannot be independently verified from the table counts alone.

---

### II-E. OpenTME Consistency

| Metric | Abstract | Section 2.13 | Consistent? |
|---|---|---|---|
| Matched patients | 284 (of 285) | 284 | YES |
| Total tests | 49,973 | 49,973 | YES (if stated) |
| FDR-significant | 14,616 | 14,616 (29.2% yield) | YES |
| After resolution control | 6,845 (46.8%) | 6,845 (46.8% survive) | YES |
| Strongest correlation | -- | PC2 vs carcinoma area rho=0.652, q=5.15e-31 | -- |

---

### II-F. External Validation Consistency

| Metric | Section 2.15 | Abstract | Consistent? |
|---|---|---|---|
| CPTAC n | 133 | 133 | YES |
| Atlas-associated genes testable | 2,276 (of 3,300) | -- | -- |
| Concordance rate | 48.6% | -- | -- |
| TCGA-LUAD n | 518 | 518 | YES |
| LUAD tier-1 drivers at FDR | 3/6 | -- | -- |
| LUAD chart-DE genes | 4,984 | -- | -- |

---

## Part III: Ready-to-Paste Replacements

Each replacement is labeled R-N and keyed to the corresponding issue from Part I. Passages marked `[AUTHOR: ...]` require author input before pasting.

---

### R-1. Title Block (BLOCKER-1)

**Replace the entire title-page author block:**

```
OLD:
Author List^1

^1 University of Missouri, Columbia, MO 65211, USA

NEW:
Chimdi Walter Ndubuisi^1

^1 Department of Electrical Engineering and Computer Science,
University of Missouri, Columbia, MO 65211, USA

Correspondence: cnptp@missouri.edu
```

---

### R-2. Abstract p-value Harmonisation (MODERATE-1)

**Option A -- keep 0.0099 (requires verifying all b = 0):**

```
OLD:
p <= 0.0099 for all five nulls

NEW:
p = 0.0099 for all five nulls (permutation test, B = 100)
```

**Option B -- use p <= 0.01 for safety:**

```
OLD:
p <= 0.0099 for all five nulls

NEW:
p <= 0.01 for all five nulls (permutation test, B = 100)
```

---

### R-3. Section 2.9 Rewired-Graph p-value (MODERATE-1)

If all five nulls genuinely have b = 0 successes, harmonize the Section 2.9 text:

```
OLD (Section 2.9, rewired graph entry):
p = 0.01

NEW:
p = 0.0099
```

Or, if using Option B above, change all Section 2.9 p-values to report as "p < 0.01" consistently.

---

### R-4. Author Contributions (BLOCKER-2)

```
OLD:
Author contributions will be finalised prior to publication.

NEW:
C.W.N. conceived the study, developed the methodology, wrote all software,
performed the experiments and analyses, and wrote the manuscript.
```

---

### R-5. Data Availability (BLOCKER-3)

**Option A -- if depositing now (preferred):**

```
OLD:
Pre-computed patient-level embeddings and atlas results will be deposited
on Zenodo upon publication.

NEW:
Pre-computed patient-level embeddings and atlas results are available on
Zenodo at [AUTHOR: INSERT DOI URL]. The TCGA-BRCA and TCGA-LUAD data
used in this study are publicly available from the Genomic Data Commons
(https://portal.gdc.cancer.gov/). The CPTAC breast-cancer proteogenomics
data are available from the CPTAC Data Portal. The OpenTME dataset is
available at https://huggingface.co/datasets/Aignostics/OpenTME.
```

**Option B -- if not depositing yet:**

```
OLD:
Pre-computed patient-level embeddings and atlas results will be deposited
on Zenodo upon publication.

NEW:
Pre-computed patient-level embeddings and atlas results will be deposited
on Zenodo concurrent with peer review. The TCGA-BRCA and TCGA-LUAD data
used in this study are publicly available from the Genomic Data Commons
(https://portal.gdc.cancer.gov/). The CPTAC breast-cancer proteogenomics
data are available from the CPTAC Data Portal. The OpenTME dataset is
available at https://huggingface.co/datasets/Aignostics/OpenTME.
```

---

### R-6. Code Availability (BLOCKER-3)

**Option A -- if depositing now (preferred):**

```
OLD:
All source code... will be made available on GitHub and archived on Zenodo
upon publication.

NEW:
All source code for atlas construction, gene-programme discovery, and
reproducibility analyses is available at [AUTHOR: INSERT GITHUB URL] and
archived on Zenodo at [AUTHOR: INSERT DOI URL].
```

**Option B -- if not depositing yet:**

```
OLD:
All source code... will be made available on GitHub and archived on Zenodo
upon publication.

NEW:
All source code for atlas construction, gene-programme discovery, and
reproducibility analyses will be made available on GitHub and archived on
Zenodo concurrent with peer review.
```

---

### R-7. "Supplementary Table 10" Fix (BLOCKER-6)

```
OLD (Section 2.6, line 227):
Full results for additional backbones are reported in Supplementary Table 10.

NEW:
Full results for additional backbones are reported in Table 10.
```

---

### R-8. Introduction "We release" Tense Fix (MAJOR-2)

**If code/data are deposited at preprint time:**

```
No change needed -- present tense is correct.
```

**If code/data are NOT yet deposited:**

```
OLD (Introduction, line 93):
We release all code, pre-computed embeddings, and a reproducibility capsule.

NEW:
We will release all code, pre-computed embeddings, and a reproducibility
capsule concurrent with peer review.
```

---

### R-9. Introduction Driver-Count Qualifier (MODERATE-4)

```
OLD (Introduction, lines 91--93):
recovers four to six FDR-significant breast-cancer driver genes

NEW:
recovers four to six FDR-significant breast-cancer driver genes
(depending on backbone and resolution configuration)
```

---

### R-10. Supplementary Information Listing Update (BLOCKER-7)

**If the Supplementary Note content exists, add to the SI listing:**

```
OLD (Supplementary Information, p. 34):
Supplementary Tables S1--S6
Supplementary Figures S1--S5

NEW:
Supplementary Note: Synthetic-manifold validation of curvature estimation.
Supplementary Tables S1--S6
Supplementary Figures S1--S5
```

**If the Supplementary Note content does not exist, update the Discussion reference:**

```
OLD (Discussion, lines 488--489):
synthetic-manifold validation shows correct sign discrimination but
limited quantitative accuracy (Supplementary Note)

NEW:
synthetic-manifold validation shows correct sign discrimination but
limited quantitative accuracy
```

---

### R-11. Null-Model Name Harmonisation in Figure 5 (BLOCKER-4)

Update Figure 5 axis labels and caption to match the text terminology:

```
OLD Figure 5 labels:          NEW (matching text):
Permuted expression     -->   Shuffled linkage
Random embeddings       -->   Random embeddings (no change)
Shuffled patients       -->   Permuted charts
Rewired graph           -->   Rewired graph (no change)
Random gene sets        -->   Random pathways
```

Update the Figure 5 caption to use the same names and briefly define each null:

```
NEW Figure 5 caption (suggested):
Figure 5. Null-model validation. Driver-gene recovery (out of six canonical
breast-cancer drivers at BH q < 0.05) for the real DINOv2 ViT-B/14 atlas
versus five null models (B = 100 permutations each): shuffled linkage
(gene--embedding associations permuted), random embeddings (Gaussian noise
replacing true embeddings), permuted charts (patient labels permuted across
charts), rewired graph (chart topology randomised), and random pathways
(random gene sets replacing curated pathways). Error bars: mean +/- s.d.
All nulls: p = 0.0099 (permutation test).
```

---

### R-12. Abstract CDH1 Rank Qualifier (MODERATE-2)

```
OLD:
CDH1 in top 3.6% of ranked genes

NEW (Option A -- add qualifier):
best-ranked driver CDH1 in top 3.6% of ranked genes

NEW (Option B -- remove specific rank):
AUDEC 1.2x random baseline
```

---

## Summary of Action Items

### Must Fix Before Upload (7 Blockers)

| ID | Issue | Action |
|---|---|---|
| BLOCKER-1 | Placeholder author block | Paste R-1 |
| BLOCKER-2 | Placeholder author contributions | Paste R-4 |
| BLOCKER-3 | "Upon publication" availability | Paste R-5, R-6 (Option A or B) |
| BLOCKER-4 | Null-model naming mismatch (Figure 5 vs text) | Paste R-11 and regenerate Figure 5 |
| BLOCKER-5 | Driver count 4/6 vs 5/6 (Table 2 vs Section 2.3) | **RESOLVED**: Table 2 correct (4/6); fix Section 2.3 text |
| BLOCKER-6 | "Supplementary Table 10" should be "Table 10" | Paste R-7 |
| BLOCKER-7 | Missing Supplementary Note from SI listing | **RESOLVED**: Supplementary Note written; paste R-10 to update SI listing |

### Strongly Recommended Before Upload (4 Major)

| ID | Issue | Action |
|---|---|---|
| MAJOR-1 | C-index 0.734 / 0.726 / 0.724 across three tables | **RESOLVED**: bootstrap median vs point estimate; add caption clarification |
| MAJOR-2 | "We release" present tense for unreleased code | Paste R-8 (if code not yet deposited) |
| MAJOR-3 | Wang et al. 2024b possibly uncited | Verify citation or remove reference |
| MAJOR-4 | Backbone list in dimensionality analysis | Clarify or correct line 713 |

### Recommended (4 Moderate)

| ID | Issue | Action |
|---|---|---|
| MODERATE-1 | Null-model p-value rounding | Paste R-2 and R-3 |
| MODERATE-2 | CDH1 "top 3.6%" is best-case rank | Paste R-12 |
| MODERATE-3 | Supplementary cross-reference sweep | Full check of all "Supplementary X" citations |
| MODERATE-4 | "Four to six" ambiguity in Introduction | Paste R-9 |

---

## Part IV: BioRxiv Submission Package Checklist

### IV-A. Required Files

| # | Item | Status | Notes |
|---|------|--------|-------|
| 1 | **Main manuscript PDF** | READY | P09_PATHOLOGY_ATLAS_SUBMISSION.pdf (34 pp) |
| 2 | **Source manuscript** (LaTeX/Word) | AUTHOR INPUT REQUIRED | bioRxiv accepts PDF only for initial submission; source needed for revisions |
| 3 | **Supplementary PDF** | NOT YET VERIFIED | Must contain: Supplementary Note (curvature validation), Tables S1--S6, Figures S1--S5 |
| 4 | **Individual figure files** | AUTHOR INPUT REQUIRED | Figures 1--7 as separate high-resolution files (EPS/PDF/TIFF, 300+ dpi); bioRxiv embeds from the manuscript PDF but high-res files aid journal submission |
| 5 | **Table source files** | OPTIONAL | Tables 1--11 as separate CSV/Excel for reproducibility |
| 6 | **Code repository** | PENDING | https://github.com/ChimdiWalter/Pathology_Atlas — scaffold created; source code must be populated |
| 7 | **Data-access statement** | IN MANUSCRIPT | Must be updated per R-5 before upload |
| 8 | **Author and affiliation confirmation** | NEEDS UPDATE | Replace "Author List" with real name per R-1 |
| 9 | **Competing-interest declaration** | READY | "The authors declare no competing interests." |
| 10 | **Funding and acknowledgements** | READY | TCGA/CPTAC acknowledgement present; add funding sources if applicable (AUTHOR INPUT REQUIRED) |
| 11 | **License selection** | TO BE SELECTED | bioRxiv offers CC-BY 4.0, CC-BY-NC 4.0, CC-BY-ND 4.0, CC-BY-NC-ND 4.0, CC0; recommend **CC-BY 4.0** for maximum reuse |
| 12 | **Subject category** | READY | Bioinformatics |
| 13 | **Keywords** | READY | computational pathology; foundation models; Riemannian geometry; image-genomic integration; gene discovery; breast cancer |

### IV-B. Supplementary Materials Inventory

| Supplementary Item | Cited In Main Text | Listed in SI Section | File Exists? |
|---|---|---|---|
| Supplementary Note (curvature validation) | Discussion line 488 | **NOT LISTED** (BLOCKER-7) | AUTHOR INPUT REQUIRED |
| Supplementary Table S1 | Section 2.14 line 393 | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Table S2 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Table S3 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Table S4 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Table S5 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Table S6 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Figure S1 | Figure 4 caption (p. 25) | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Figure S2 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Figure S3 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Figure S4 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |
| Supplementary Figure S5 | Not explicitly cited | Listed | AUTHOR INPUT REQUIRED |

### IV-C. Reproducibility Capsule Checklist

The following should be included in the GitHub repository or Zenodo archive:

| Component | Category | Status |
|---|---|---|
| `environment.yml` / `requirements.txt` | Environment | CREATED in repo |
| `configs/default_config.yaml` | Configuration | CREATED in repo |
| Atlas construction scripts | Code | Scaffold created; source code needed |
| Gene discovery scripts | Code | Scaffold created; source code needed |
| Null-model validation scripts | Code | Scaffold created; source code needed |
| Figure generation scripts | Code | Scaffold created; source code needed |
| Pre-computed embeddings (9 backbones × 285 patients) | Derived data | To be deposited on Zenodo |
| Atlas coordinates and chart assignments | Derived data | To be deposited on Zenodo |
| Gene lists per backbone per discovery mode | Processed output | To be deposited on Zenodo |
| Instructions for accessing TCGA-BRCA WSIs | Documentation | README contains data access table |
| Instructions for accessing CPTAC-BRCA data | Documentation | README contains data access table |
| Instructions for accessing OpenTME features | Documentation | README contains data access table |
| TCGA/CPTAC patient ID mapping files | Processed data | AUTHOR INPUT REQUIRED |
| Foundation model weight download instructions | Documentation | AUTHOR INPUT REQUIRED |

### IV-D. Materials That Cannot Be Redistributed

| Material | Reason | Access Mechanism |
|---|---|---|
| TCGA-BRCA/LUAD whole-slide images | dbGaP controlled access | GDC Data Portal + dbGaP application |
| TCGA RNA-seq expression matrices | Public but large | GDC Data Portal download |
| Foundation model weights (UNI, CONCH, Phikon) | Model-specific licenses | See respective model pages |
| CHIEF model weights | Not publicly available at time of analysis | N/A |

---

## Part V: Coauthor Approval Email

Since this is a sole-author manuscript, the coauthor approval step is simplified. However, if any additional authors are added before submission, use the following template.

### V-A. Sole-Author Confirmation Checklist

As the sole author, confirm the following before uploading:

- [ ] I confirm my full name and affiliation as listed on the title page
- [ ] I confirm the CRediT statement accurately reflects my contributions
- [ ] I have reviewed the final manuscript PDF including all figures and tables
- [ ] I have reviewed the supplementary materials for completeness
- [ ] I approve posting this work on bioRxiv under the selected Creative Commons licence
- [ ] I have no competing interests to disclose (or have disclosed them)
- [ ] I have secured any required institutional approvals for preprint posting
- [ ] All data sources are properly acknowledged (TCGA, CPTAC, OpenTME)

### V-B. Template Email for Future Coauthors (If Applicable)

If coauthors are added before submission, send the following:

---

**Subject:** Approval requested: bioRxiv preprint — Geometric Decoding of Pathology Foundation Models

Dear [Coauthor Name],

I am preparing to submit the following manuscript as a preprint on bioRxiv:

**Title:** Geometric Decoding of Pathology Foundation Models Reveals Morphology-Encoded Gene Programmes in Breast Cancer

Please review the attached manuscript and supplement, and confirm the following by **[DEADLINE DATE]**:

1. You approve your inclusion as a coauthor and agree with the author ordering
2. Your name and affiliation are listed correctly
3. You approve the CRediT authorship contribution statement
4. You have reviewed the manuscript (including abstract, results, methods, figures, tables, and supplementary materials)
5. You approve public posting of this work on bioRxiv
6. You have disclosed any competing interests (or confirm you have none)

The preprint will be posted under a **CC-BY 4.0** licence. Once posted, the preprint will be publicly accessible and permanently citable via its DOI.

If you have concerns or corrections, please reply before the deadline above.

Thank you,
Chimdi Walter Ndubuisi
Department of Electrical Engineering and Computer Science
University of Missouri-Columbia
cnptp@missouri.edu

---

## Part VI: Final Release Sequence

### Step-by-step submission protocol

| Step | Action | Depends On | Est. Time | Status |
|---|---|---|---|---|
| **1** | Resolve authorship: replace "Author List" with real name and affiliation | — | 5 min | Apply R-1 |
| **2** | Finalise CRediT contributions: replace placeholder | Step 1 | 5 min | Apply R-4 |
| **3** | ~~Resolve BLOCKER-5~~ **DONE**: fix Section 2.3 text from "five" to "four", remove CDH1 | — | 5 min | Apply correction from NUMERICAL_CORRECTIONS.md |
| **4** | ~~Resolve MAJOR-1~~ **DONE**: add clarifying caption text to Tables 6, 7, 8 | — | 10 min | Apply corrections from NUMERICAL_CORRECTIONS.md |
| **5** | Harmonise null-model names: update Figure 5 labels and caption | — | 30 min | Apply R-11, regenerate figure |
| **6** | Fix "Supplementary Table 10" → "Table 10" (BLOCKER-6) | — | 5 min | Apply R-7 |
| **7** | ~~Resolve Supplementary Note (BLOCKER-7)~~ **DONE**: content written in `results/supplementary/SUPPLEMENTARY_NOTE_curvature_validation.md` | — | 10 min | Include in supplementary PDF, update SI listing |
| **8** | Fix all MODERATE issues: p-value rounding, CDH1 qualifier, driver-count phrasing, cross-references | Steps 3--7 | 30 min | Apply R-2, R-3, R-9, R-12 |
| **9** | Verify Wang et al. 2024b citation (MAJOR-3) | — | 10 min | AUTHOR INPUT REQUIRED |
| **10** | Clarify backbone list in dimensionality analysis (MAJOR-4) | — | 10 min | AUTHOR INPUT REQUIRED |
| **11** | Update Data Availability with live links or corrected timeline | — | 15 min | Apply R-5 |
| **12** | Update Code Availability with GitHub URL | Step 16 | 15 min | Apply R-6 with URL |
| **13** | Fix Introduction tense ("We release" → "We will release" or keep if deposited) | Step 11 | 5 min | Apply R-8 |
| **14** | Complete supplementary materials: verify Tables S1--S6, Figures S1--S5, Supplementary Note | Step 7 | 2--4 hrs | AUTHOR INPUT REQUIRED |
| **15** | Cross-check ALL supplementary citations in main text against SI listing | Step 14 | 30 min | Manual check |
| **16** | Populate GitHub repository with source code | — | 4--8 hrs | Populate `src/` modules |
| **17** | Deposit pre-computed embeddings and atlas results on Zenodo | Step 16 | 1--2 hrs | AUTHOR INPUT REQUIRED |
| **18** | Obtain Zenodo DOI and GitHub URL; paste into manuscript | Steps 16, 17 | 15 min | Update R-5, R-6 |
| **19** | Self-review the sole-author checklist (Part V-A) | Steps 1--18 | 15 min | Checklist above |
| **20** | Generate final manuscript PDF; visual inspection of all pages | Step 19 | 30 min | Recompile LaTeX |
| **21** | Upload to bioRxiv under **Bioinformatics** category | Step 20 | 15 min | https://submit.biorxiv.org |
| **22** | Record bioRxiv DOI | Step 21 | Immediate | Save for journal submission |
| **23** | Submit to target journal (with bioRxiv DOI in cover letter) | Step 22 | 1 hr | AUTHOR INPUT REQUIRED: journal selection |
| **24** | Post bioRxiv revision when substantive changes are made during review | Step 23 | As needed | Update via bioRxiv dashboard |
| **25** | Update bioRxiv record with journal citation and DOI after acceptance | Step 24 | 5 min | Link journal article |

### Estimated Total Timeline

| Phase | Steps | Est. Duration |
|---|---|---|
| Manuscript corrections (blockers + majors) | 1--10 | **~1 day** (3 blockers + 1 major already resolved) |
| Supplementary completion | 14--15 | Half day (Supplementary Note already written) |
| Repository and data deposition | 16--18 | 1--2 days |
| Final review and upload | 19--22 | Half day |
| **Total to bioRxiv** | **1--22** | **2--3 working days** |

### Post-Submission Actions

1. **Monitor bioRxiv screening** — bioRxiv performs a basic screening check (typically 24--48 hours). Address any flagged issues promptly.
2. **Tweet/announce** — share the bioRxiv DOI once live. Include key figures and a brief thread summarising the contribution.
3. **Journal submission** — bioRxiv preprints are accepted by most computational biology and bioinformatics journals. Consider: *Bioinformatics*, *Nature Methods*, *Genome Biology*, *Nature Communications*, *PLOS Computational Biology*, or *Briefings in Bioinformatics*.
4. **Zenodo versioning** — if you update the code or data after preprint posting, create a new Zenodo version and update the DOI in the bioRxiv revision.

---

*End of Preprint-Readiness Audit (Parts I--VI).*
*Audit date: 2026-07-24*
*Prepared for: Chimdi Walter Ndubuisi*
