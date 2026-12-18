TP53 MUTATION ASSOCIATES WITH HIGH ALDH1A1 RNA EXPRESSION IN ACUTE MYELOID LEUKEMIA

README v2.0

1. CENTRAL FINDING

Across four separately analyzed acute myeloid leukemia (AML) resources, TP53 mutation status is reproducibly associated with higher ALDH1A1 RNA expression.

The evidence chain comprises:

  1. eCHROMA/Ochi: discovery followed by prespecified full-population generalization;
  2. Beat AML: prospective external validation;
  3. TCGA-LAML: prospective external validation; and
  4. Leucegene/GSE232129: separately prospectively contracted external validation.

The common result is directional: ALDH1A1 RNA is higher in the TP53-mutated or cohort-defined TP53-positive group under each resource's explicitly stated TP53 classification framework.

This release establishes a reproducible cross-resource RNA-expression association. It does not establish direct TP53 regulation of ALDH1A1, causation, mediation, or the molecular or cellular mechanism responsible for the association.


2. EVIDENCE AT A GLANCE

eCHROMA/Ochi

  Population: n = 1,366
  TP53_MUT = 162
  TP53_WT  = 1,204
  Primary adjusted effect = +2.15480668287226
  Prespecified positive-direction P = 8.4059833837231e-32
  Robustness: 1,366 leave-one-specimen-out estimates all positive; every corresponding 95% CI excluded zero positively.
  Interpretation: strong full-Ochi generalization.

Beat AML

  Population: n = 409
  TP53_MUT = 36
  TP53_WT  = 373
  Primary effect = +2.08006728208067
  Prespecified positive-direction one-sided P = 1.1046671098957e-7
  Robustness: complete leave-one-patient-out directional and positive-CI persistence.
  Interpretation: prospective external validation supported.

TCGA-LAML

  Population: n = 170
  TP53_MUT = 14
  TP53_WT  = 156 within the mutation-covered population
  Primary effect = +1471.8937198718
  Prespecified positive-direction one-sided P = 0.0179468547620438
  Robustness: effect remained positive in all 170 leave-one-patient-out and all 14 leave-one-TP53-mutant-out analyses; complete leave-one-out positive-CI persistence was not observed.
  Interpretation: positive directional external validation with limited leave-one-out CI robustness.

Leucegene/GSE232129

  Population: n = 452
  TP53_CURATED_MUTATION_PRESENT = 55
  NO_CURATED_TP53_MUTATION_REPORTED_IN_PORTAL = 397
  Primary endpoint: ALDH1A1 RSEM-unstranded TPM, log2(TPM + 1)
  Delta mean = +1.14025911585719
  Ratio-scale equivalent = 2.20420608357589
  Welch one-sided P = 0.000191930387963958
  Wilcoxon one-sided P = 5.77074856657178e-05
  Robustness: 55/55 leave-one-positive-out effects positive; 55/55 one-sided P < 0.05.
  Interpretation: SUPPORTIVE.

The Leucegene comparison group is explicitly not relabeled as genomically proven TP53_WT.

Raw expression coefficients are not pooled across resources and are not assumed to be numerically interchangeable across source-specific expression scales.


3. DISCOVERY AND VALIDATION LINEAGE

The evidence developed in bounded stages.

A DRA-guided assessment identified lower ARID1A RNA and higher ALDH1A1 RNA in TP53-mutated samples in an eCHROMA/Ochi subgroup. The ARID1A-low observation, together with prior biological considerations concerning ARID1A and ALDH1A1, motivated focused examination of ALDH1A1 rather than an unrestricted genome-wide search.

Prespecified full-population Ochi analysis then separated the two observations:

  ARID1A-low did not generalize.
  ALDH1A1-high generalized strongly.

The positive ALDH1A1 direction was subsequently frozen before external testing in Beat AML and, later, TCGA-LAML. Both external resources reproduced the prespecified positive direction, with the TCGA-LAML leave-one-out CI limitation retained explicitly.

The three-resource record was then preserved in Zenodo v1.

Leucegene was assessed afterward under a separately frozen validation contract and execution specification. Its population, sample linkage, expression representation, endpoint, transformation, effect direction, primary test, robustness analyses, and interpretation categories were fixed before ALDH1A1 expression was opened.

The resulting four-resource evidence layer was then source-verified and frozen for this release.

For the detailed chronology and what was known before each validation, see:

  DISCOVERY_AND_VALIDATION_LINEAGE_v2.0.txt


4. WHY THIS RESULT IS STRONG

The strength of the result does not depend on treating all four datasets as identical.

It rests on repeated recovery of the same biological direction under distinct resource definitions and analytical contexts, including prospectively specified external validations.

The validation process was discriminating rather than automatically confirmatory: the companion ARID1A-low observation failed full-population generalization, whereas ALDH1A1-high survived that test and subsequent external validations.

The record also retains the weaker aspect of the TCGA-LAML robustness analysis rather than hiding it. TCGA-LAML preserved positive direction under every omission analysis, but some leave-one-out confidence intervals crossed zero.

Leucegene then contributed an additional prospectively contracted validation with concordant Welch and Wilcoxon inference and 55/55 directional and inferential leave-one-positive-out persistence.

These features support a robust cross-resource association while preserving the distinction between reproducibility and causality.


5. WHAT IS NOT CLAIMED

This release does not claim that:

  - TP53 mutation directly transcriptionally regulates ALDH1A1;
  - TP53 mutation is proven to be the sole or root cause of ALDH1A1 elevation;
  - a TP53 -> ARID1A -> ALDH1A1 pathway has been established;
  - ARID1A mediates the general four-resource association;
  - increased ALDH1A1 RNA necessarily implies proportional protein abundance or enzymatic activity;
  - the bulk-RNA association has been resolved into malignant-cell-intrinsic state versus differentiation or cellular composition;
  - the finding is a clinical diagnostic, prognostic, predictive, or treatment-selection biomarker.

The evidence concerns a reproducible RNA-expression association.


6. OPEN MECHANISTIC QUESTION

What shared consequence of TP53 mutation enables the ALDH1A1-high RNA phenotype to recur across acute myeloid leukemia populations with differing chromatin, differentiation, and cellular-composition states?

This question is motivated by the reproducibility of the TP53-associated ALDH1A1-high RNA direction across distinct AML resources; the present evidence does not establish which molecular or cellular mechanism produces that convergence.

The phrase "differing chromatin, differentiation, and cellular-composition states" is presented here as the biological context motivating future work, not as a claim that this release performed a harmonized ALDH1A1-specific chromatin, differentiation, or composition analysis across all four resources.

Priority future work should distinguish among malignant-cell-intrinsic state, differentiation state, cellular composition, TP53 functional consequences, transcriptional regulation, RNA stability, metabolic/stress adaptation, and combinations of these mechanisms.


7. AUTHORITATIVE FILES

Scientific interpretation

  SCIENTIFIC_SUMMARY_v2.0.txt
  SHA256: 840BC5F7ACCF643319F0DFEC4B76BE5EE7CA6277E4A298FF7A0FF15633E3391C

Discovery and validation chronology

  DISCOVERY_AND_VALIDATION_LINEAGE_v2.0.txt
  SHA256: FC7344F3120B56CB68B472255862405F730BCD8586668CA921AA561F2D6D6089

Methods and interpretive boundaries

  METHODS_AND_LIMITATIONS_v2.0.txt
  SHA256: F4ACE8121FAE0A37AA92971E2CE535E81A6D84AF8B942A5BC89665CA917C2656

Authoritative semantic evidence ledger

  FOUR_COHORT_EVIDENCE_TABLE_v2.1.1.tsv
  SHA256: 2EDD9B9CE389387B9AF4CE54AD049DF54D9B8336E931B41FC323B899FDC411A8

Evidence provenance

  FOUR_COHORT_EVIDENCE_PROVENANCE_v2.1.1.tsv
  SHA256: 89795D06CE5699BBD1120CCDF5665C4DC7C4765C2353F4325B824F0DC99D3C81

Evidence QC

  FOUR_COHORT_EVIDENCE_QC_v2.1.1.tsv
  SHA256: F754164166C77D79301F7AE974385BDEDFFD82A819C2091A0B4CB939B8FFD595

Evidence-layer manifest

  SHA256SUMS_FOUR_COHORT_EVIDENCE_v2.1.1.txt
  SHA256: 689D06EDED8C466FDF9EE99AB68C079A286436FCC807D27A9DD76E539262EB6B

Governing release contract

  TP53_ALDH1A1_AML_FourCohort_Release_v2.0_Contract.txt
  SHA256: D6FE0FB902E8FF47FC256EDB54B2990B90A06E8DE3FDB4116FDF5ABD0617E72B

Earlier builder and draft-ledger attempts are retained as provenance and are not the authoritative scientific evidence layer.


8. RELEASE AND DOI LINEAGE

Previous Zenodo version:

  DOI: 10.5281/zenodo.25129090

Reserved Zenodo v2 DOI:

  DOI: 10.5281/zenodo.25148922

This v2 release extends the prior three-resource record by incorporating the separately prospectively contracted Leucegene validation and a source-verified four-resource semantic evidence layer.


9. CREATOR

Spiros Vlahopoulos
ORCID: 0000-0001-6245-3863
Affiliation: A' Department of Pediatrics, University Research Institute of Maternal and Child Health and Precision Medicine, National and Kapodistrian University of Athens, Thivon & Livadias 8 Str., Athens, 11527, Greece.


10. RECOMMENDED CITATION

Use the Zenodo v2 DOI for this four-resource release:

  10.5281/zenodo.25148922

The previous DOI remains the historical earlier version of the record:

  10.5281/zenodo.25129090

When describing the result, a concise formulation is:

  TP53 mutation associates with high ALDH1A1 RNA expression in acute myeloid leukemia.

When greater precision is required, especially for Leucegene, retain the cohort-specific TP53 group definitions documented in the evidence ledger and Methods and Limitations.


11. EVIDENCE STATUS

  FOUR_COHORT_EVIDENCE_LAYER_v2.1.1 = FROZEN
  SemanticAnchorsVerified = YES
  StatisticsReconstructed = NO
  ExpressionMatricesOpenedDuringLedgerBuild = NO
  CrossDatasetRawEffectPooling = NO

The central scientific conclusion is an association with cross-resource reproducibility.

The biological origin and causal mechanism remain open questions.


END OF README v2.0
