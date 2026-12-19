# Supplementary Note: worked examples of the deterministic rule layer

All Δ values are NTv3-650M (64 kb) Alt−Ref probabilities. Rules evaluated in tier order; primary conditions OR, secondary AND; first match assigned; all matches retained in `NT_All_Mechanisms`.

### chr1:1232279 A>G (B3GALT6; ClinVar Pathogenic; VCV60484)
- **Why shown:** Tier-0 rule; single primary condition
- **Δ elements with |Δ|≥0.05:** {'polyA_signal': -0.147, 'enhancer_Tissue_specific': 0.055, 'promoter_Tissue_invariant': -0.072, '5UTR-': 0.06, '3UTR-': 0.054, 'start_codon': -0.284, 'ORF': -0.135}; LLR=-1.62; MLM_Prior=0.01
- **All rules fired (priority order):** START_LOSS(P0); START_LOSS_WITH_ORF_DISRUPTION(P2); ORF_CHANGE(P4)
- **Assigned (first match):** `START_LOSS` — Loss of translation initiation codon; trigger start_codon=-0.284
- **ClinVar rationale (excerpt):** DESC: Reported in five Japanese patients diagnosed with spondyloepimetaphyseal dysplasia with joint laxity type 1 (currently referred to as spEDS), four of whom harbored an additional missense variant in the B3GALT6 gene (Nakajima et al.,2013); Initiation codon variant in a gene for which loss of function is a known mechanism of disease; an alternate in-frame possible start codon is located at cod
- **Judge:** CONCORDANT — NT signals directly support the rationale by predicting a significant loss of the start codon and ORF probabilities, alongside a strong negative LLR for the mutation.

### chr16:2053453 G>A (TSC2; ClinVar Pathogenic; VCV50064)
- **Why shown:** Tier-0 rule wins over lower-tier exon/intron rules that also fired (conflict resolved by priority)
- **Δ elements with |Δ|≥0.05:** {'exon': 0.313, 'intron': -0.534, 'splice_donor': -0.253, 'polyA_signal': 0.051, 'enhancer_Tissue_specific': 0.189, 'enhancer_Tissue_invariant': 0.085, 'promoter_Tissue_specific': 0.064, '3UTR+': 0.117, '3UTR-': -0.093, 'skipped_exon': 0.149, 'always_on_exon': 0.184, 'ORF': 0.356}; LLR=-1.65; MLM_Prior=0.33
- **All rules fired (priority order):** SPLICE_SITE_DESTROYED(P0); SPLICE_INDUCED_EXONIZATION(P1); CRYPTIC_ORF_GAIN(P3); CRYPTIC_ORF_GAIN_WITH_INTRON_LOSS(P3); RECIPROCAL_EXON_GAIN_INTRON_LOSS(P3); SPLICE_CHANGE(P4); REGULATORY_CHANGE(P4); EXON_CHANGE(P4); ORF_CHANGE(P4); INTRON_CHANGE(P4); UTR_CHANGE(P4); SEQUENCE_CONSTRAINED(P5)
- **Assigned (first match):** `SPLICE_SITE_DESTROYED` — Loss of canonical splice donor or acceptor site; trigger splice_donor=-0.253
- **ClinVar rationale (excerpt):** DESC: This sequence change affects a donor splice site in intron 4 of the TSC2 gene. It is expected to disrupt RNA splicing. Variants that disrupt the donor or acceptor splice site typically lead to a loss of protein function (PMID: 16199547), and loss-of-function variants in TSC2 are known to be pathogenic (PMID: 10205261, 17304050). This variant is not present in population databases (gnomAD no 
- **Judge:** CONCORDANT — BED signals show a significant loss of splice_donor and intron probabilities, directly supporting the ClinVar rationale of canonical donor splice site disruption in TSC2.

### chr1:94029515 C>T (ABCA4; ClinVar Pathogenic; VCV99288)
- **Why shown:** two Tier-1 rules fire; tie broken by declaration order (EXON_LOSS before CODING_LOSS)
- **Δ elements with |Δ|≥0.05:** {'protein_coding_gene': -0.063, 'exon': -0.358, 'intron': 0.325, 'splice_donor': 0.168, 'splice_acceptor': 0.094, 'skipped_exon': -0.327, 'ORF': -0.336}; LLR=-2.20; MLM_Prior=0.81
- **All rules fired (priority order):** EXON_LOSS(P1); CODING_LOSS(P1); ORF_DISRUPTION(P1); INTRON_RETENTION(P3); RECIPROCAL_EXON_LOSS_INTRON_GAIN(P3); SPLICE_CHANGE(P4); EXON_CHANGE(P4); ORF_CHANGE(P4); INTRON_CHANGE(P4); SEQUENCE_CONSTRAINED(P5)
- **Assigned (first match):** `EXON_LOSS` — Loss of exon identity; trigger exon=-0.358
- **ClinVar rationale (excerpt):** DESC: ACMG categories: PS3,PS4,PM3,PP1,PP4,PP5 | The variant is observed at an extremely low frequency in the gnomAD v4.1.0 dataset (total allele frequency: <0.001%). Predicted Consequence/Location: Frameshift: predicted to result in a loss or disruption of normal protein function through nonsense-mediated decay (NMD) or protein truncation. Multiple pathogenic variants are reported downstream of t
- **Judge:** CONCORDANT — NT signals strongly support pathogenicity, showing significant disruption of exon/ORF features and high sequence constraint (LLR -2.2), consistent with the reported functional damage and coding disruption.

### chr1:11996170 A>G (MFN2; ClinVar Pathogenic; VCV476772)
- **Why shown:** Tier-4 change-only rule (|Δ|≥0.08) with no structural loss
- **Δ elements with |Δ|≥0.05:** {'enhancer_Tissue_specific': 0.064, 'enhancer_Tissue_invariant': 0.1, 'promoter_Tissue_specific': 0.129}; LLR=-2.59; MLM_Prior=0.68
- **All rules fired (priority order):** REGULATORY_CHANGE(P4); SEQUENCE_CONSTRAINED(P5)
- **Assigned (first match):** `REGULATORY_CHANGE` — Detectable change in regulatory element; trigger promoter_Tissue_specific=0.129
- **ClinVar rationale (excerpt):** DESC: The heterozygous p.Lys109Arg variant in MFN2 was identified by our study in 1 individual with Charcot-Marie-Tooth disease. Trio exome analysis showed this variant to be de novo. The p.Lys109Arg variant in MFN2 has been reported in 3 individuals with Charcot-Marie-Tooth disease (PMID: 31315766, 28660751, 33258288), and was absent from large population studies. This variant has been reported i
- **Judge:** CONCORDANT — NT MLM signals show a strong negative LLR (-2.592), indicating high evolutionary conservation and sequence constraint, which aligns with the ClinVar rationale describing a pathogenic missense variant.

### chr1:1050449 G>A (AGRN; ClinVar Pathogenic; VCV1284257)
- **Why shown:** Tier-5 fallback: no BED rule fired; LLR≤-1 AND MLM_Prior≥0.3
- **Δ elements with |Δ|≥0.05:** {}; LLR=-1.05; MLM_Prior=0.46
- **All rules fired (priority order):** SEQUENCE_CONSTRAINED(P5)
- **Assigned (first match):** `SEQUENCE_CONSTRAINED` — Position under sequence constraint — MLM confident in REF and strongly prefers it over ALT; trigger LLR=-1.055
- **ClinVar rationale (excerpt):** DESC: This sequence change replaces valine, which is neutral and non-polar, with methionine, which is neutral and non-polar, at codon 1667 of the AGRN protein (p.Val1667Met). This variant is present in population databases (rs770750909, gnomAD 0.006%). This missense change has been observed in individual(s) with clinical features of AGRN-related conditions (PMID: 35670010). ClinVar contains an ent
- **Judge:** CONCORDANT — Moderate negative LLR supports sequence constraint (aligning with PolyPhen-2's disruptive prediction). Significant CAGE losses suggest a potential regulatory effect on expression, providing additional functional evidence for this VUS.

### chr1:1804496 T>C (GNB1; ClinVar Pathogenic; VCV521213)
- **Why shown:** no rule fired on a pathogenic missense; honest miss
- **Δ elements with |Δ|≥0.05:** {'5UTR-': -0.053}; LLR=0.33; MLM_Prior=0.18
- **All rules fired (priority order):** (none)
- **Assigned (first match):** `UNCERTAIN_SIGNIFICANCE` — No NT signal above noise floor; trigger 
- **ClinVar rationale (excerpt):** DESC: Not observed at significant frequency in large population cohorts (gnomAD); In silico analysis supports that this missense variant has a deleterious effect on protein structure/function; This variant is associated with the following publications: (PMID: 27668284, 28087732, 30194818, 35982159, 33057194) | Criteria applied: PS2,PM2,PM5,PP2,PS4_MOD,PP3 | This sequence change replaces aspartic a
- **Judge:** DISCORDANT — NT fails to capture pathogenicity; the MLM shows a slightly positive LLR (suggesting the variant is neutral/favored) and BED signals are negligible, contradicting the established protein-disrupting mechanism.

### chr10:27968923 C>T (ODAD2; ClinVar Benign; VCV541504)
- **Why shown:** false structural call on a benign variant (discordant)
- **Δ elements with |Δ|≥0.05:** {'protein_coding_gene': -0.058, 'exon': -0.621, 'intron': 0.349, 'splice_donor': -0.513, 'splice_acceptor': -0.207, 'CTCF-bound': 0.089, 'enhancer_Tissue_specific': 0.208, '5UTR-': -0.252, '3UTR+': -0.068, 'skipped_exon': -0.497, 'always_on_exon': -0.181, 'ORF': -0.576}; LLR=-1.53; MLM_Prior=0.00
- **All rules fired (priority order):** SPLICE_SITE_DESTROYED(P0); SPLICE_INDUCED_INTRON_RETENTION(P1); EXON_LOSS(P1); CODING_LOSS(P1); ORF_DISRUPTION(P1); REGULATORY_GAIN(P2); INTRON_RETENTION(P3); RECIPROCAL_EXON_LOSS_INTRON_GAIN(P3); SPLICE_CHANGE(P4); REGULATORY_CHANGE(P4); EXON_CHANGE(P4); ORF_CHANGE(P4); INTRON_CHANGE(P4); UTR_CHANGE(P4)
- **Assigned (first match):** `SPLICE_SITE_DESTROYED` — Loss of canonical splice donor or acceptor site; trigger splice_donor=-0.513
- **ClinVar rationale (excerpt):** DESC: This alteration is classified as benign based on a combination of the following: seen in unaffected individuals, population frequency, intact protein function, lack of segregation with disease, co-occurrence, RNA analysis, in silico models, amino acid conservation, lack of disease association in case-control studies, and/or the mechanism of disease or impacted region is inconsistent with a k
- **Judge:** DISCORDANT — NT signals strongly predict splicing, ORF, and transcriptional disruption (BED/BW deltas > 0.4), which directly contradicts ClinVar's benign classification and evidence of intact RNA/protein function.
