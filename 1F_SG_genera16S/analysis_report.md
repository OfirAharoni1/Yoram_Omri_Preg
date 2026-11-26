# Targeted SG analysis of Figure 1F 16S genera

Only the exact 14 requested genus names were considered. The existing species-only SG normalization, exact pairwise species intersection, sample filtering, SAMBA genus representation and signed Mann–Whitney calculation were retained. SG tests use raw two-sided p < 0.05 with no multiple-testing correction. Missing taxa were not zero-filled or substituted.

Escherichia was tested in all four pairs: three significant positive scores and one nonsignificant positive score. Original 16S saved results contain three significant positive scores, so significant directions agree. These are independent cohorts, not matched samples. The original 16S saved p-values include correction; significance counts are not an equivalent raw-p comparison. Missing 16S saved entries do not establish absence or nonsignificance.

SG genera unavailable for testing in all four pairs: Bariatricus, CAG-217, Peribacillus, Staphylococcus, DTU014, G11, RUG762, Anaerofilum_74150, DTU012, Laedolimicola, Ornithomonas, SFM01, UBA5905.

Staphylococcus occurs in PRJNA1247940 only, leaving no shared species with either control project. SG has Anaerofilum in some projects, but this is not an exact match for Anaerofilum_74150; no synonym equivalence is assumed. The taxonomy_matching.csv file lists exact per-project eligible genus paths and unverified similar strings, which are never used for testing.

Requested genera without exact entries in the original saved 16S Figure 1F results: Peribacillus, Ornithomonas, SFM01. The supplied target list is retained unchanged despite this discrepancy.

Positive scc generally indicates larger SAMBA genus values in pregnancy. The original +0.5 score offset is preserved, including ties; scc is sample-size-dependent and is not a standardized effect size. SAMBA genus values average species children rather than summing genus abundance.

Validation: all 56 genus/pair records checked, significance exactly follows raw p < 0.05, unavailable entries remain missing, and all pairwise sample counts reproduce existing SG runs. All four raw p-values and signed scores independently reproduce Mann–Whitney tests on genus values from the existing normalized pairwise SG inputs. No target genus had an overlapping saved SG score for direct comparison.
