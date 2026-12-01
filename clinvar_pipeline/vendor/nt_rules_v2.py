"""
MAGI mechanism rules, rule set v2: every v2 rule in one place.

v1 (the rules published in the MAGI paper, Supplementary Table S1) stays frozen in
nt_mechanism_assignment.py. That module also holds the engine that applies
both rule sets, the derived features v2 uses (add_derived_features) and
FEATURE_SCALES. Use the rules through it:

    import nt_mechanism_assignment as nma
    rules = nma.get_hypothesis_logic("snp", ruleset="v2")   # 34 rules; indel: 39
    df = nma.add_derived_features(df, "snp", track_metadata=...)  # FS_, NMD_, EXPR_, LFC_, REG_
    df = nma.assign_mechanisms_vectorized(df, rules)

or run_assignment(..., ruleset="v2"), which does both. RULESET_DEFAULT in
nt_mechanism_assignment.py gives this repository's default.

HOW A RULE IS WRITTEN
  "primary":     conditions, OR'ed: any one is enough
  "secondary":   conditions, AND'ed: all must hold (may be empty)
  "priority":    tier, 0 (definitive loss) to 5 (sequence-model fallback)
  "description": the hypothesis, as written to NT_Description
  "source":      "annotation" for rules from allele lengths / transcripts rather
                 than the model (default "model"); NT_Model_Mechanism skips them
  A condition is {"feature", "threshold", "direction"}:
    "negative" value <= threshold, "positive" value >= threshold,
    "any" |value| >= threshold.
  "ref_min" (optional): presence guard; the matching REF_ value (REF_BED_<element>)
    must be >= ref_min, i.e. the element is predicted present on the reference.
  "missing": "fail" (optional): the condition fails when its input is missing.
    Without it a missing value reads as 0. The coding-context guards need it,
    because 0 would read as "outside the ORF"; the DNase-contradiction guards
    (change 26) accept 0 on purpose, so they pass when DNase is not available.

HOW RULES ARE APPLIED (assign_mechanisms_vectorized)
  The primary call (NT_Mechanism) is the first rule that fires, by tier and
  then by the order rules are written here (shared rules, then the indel
  rules). NT_All_Mechanisms lists every rule that fired. No rule:
  UNCERTAIN_SIGNIFICANCE. A missing feature is treated as 0 (with a warning
  unless it is an optional input).

FEATURE SCALES (full list: FEATURE_SCALES in nt_mechanism_assignment.py)
  D_BED_<element>    ALT minus REF of sigmoid(class-1 logit) for one of the 21
                     annotation elements; in [-1, 1]. A squashed probability, not
                     the head's softmax (ranks agree; softmax ~ sigmoid(2*logit)).
  REF_BED_<element>  the REF value of the same score, in [0, 1].
                     REF_BED_ORF <= 0.5 = "outside the predicted ORF" (non-coding).
  LFC_max_abs_DNase  signed largest log2((raw_alt+1)/(raw_ref+1)) over DNase-seq
                     tracks; raw coverage recovered from the stored sigmoid
                     (raw = logit(p)); saturated tracks (p = 1) skipped.
  REG_dominant_sign  sign of the regulatory-element change that is largest relative
                     to its noise floor (|delta| / floor) among the 5 elements.
  SPLICE_max_abs_delta  max(|D_BED_splice_donor|, |D_BED_splice_acceptor|).
  SPLICE_min_delta   min(D_BED_splice_donor, D_BED_splice_acceptor): the larger loss.
  FS_frameshift / FS_inframe   allele length change mod 3 (0/1 flags).
  NMD_predicted / NMD_escape / PTC_in_table  from the MANE premature-stop table
                     (ptc_distance_vs_signal.py; 50-nt rule); PTC_in_table = 1 when
                     the indel is in the table (its NMD status is known).
  MLM_KL_max (nats), EMB_cosine_dist   indel sequence-model features.

NOT RULES: NT_Tags (GTEx RNA-coverage tags) and NT_Context are annotations
written next to the call; see rna_tags() and coding_context().
"""
import copy

# =============================================================================
# RULE SET v2: CHANGES FROM v1
# =============================================================================
#
# Changes from v1, each checked on the ClinVar cohorts (40,976 SNVs / 13,064
# indels with labels; 9,786 / 12,301 with rationale text) and reviewed
# independently. Reproduce with analyses/calibrate_rule_thresholds.py.
#
#   1. SNV SEQUENCE_CONSTRAINED removed. It fired on 43% of SNVs with a
#      pathogenic fraction equal to background (log2 OR 0.13). NTv3 LLR has no
#      pathogenic/benign signal (AUROC 0.515, also 0.516 inside coding sequence)
#      and no correlation with phyloP, GPN-MSA or CADD (|rho| <= 0.05); no
#      LLR/MLM_Prior threshold fixed this; masked LLR is no better
#      (analyses/masked_llr_validation). SNVs with no rule match stay
#      UNCERTAIN_SIGNIFICANCE; the NT_Context column says whether they sit in
#      the predicted ORF.
#   2. Indel tier 5 rebuilt as SEQUENCE_MODEL_DISRUPTED (KL_max or embedding
#      distance). MLM_logprob_delta is dropped: AUROC 0.53 among non-frameshift
#      indels vs 0.64 (KL_max) and 0.67 (EMB_cosine_dist).
#   3. Indel coding consequences (source "annotation"; NT_Model_Mechanism keeps
#      the model-only call): FRAMESHIFT_NMD / FRAMESHIFT_NMD_ESCAPE (tier 0)
#      from the PTC table of ptc_distance_vs_signal.py; generic FRAMESHIFT
#      (|len diff| mod 3 != 0 inside the predicted ORF, REF_BED_ORF >= 0.5) only
#      when no PTC table is supplied; INFRAME_INDEL (tier 1).
#   4. SPLICE_SITE_WEAKENED (tier 1): donor/acceptor present at REF (>= 0.5)
#      and reduced by 0.08-0.2 (benign p99 0.068 / 0.049). Primary call for
#      117 SNVs (after changes 16 and 24), 91% pathogenic; 90% of the 39 with
#      rationale text mention splicing.
#   5. EXON_LOSS threshold -0.2 -> -0.15, absorbing CODING_LOSS (which only won
#      in the -0.2..-0.15 band).
#   6. START_LOSS_WITH_UTR_EXTENSION / START_LOSS_WITH_ORF_DISRUPTION replaced
#      by START_CODON_WEAKENED (tier 2): -0.15 < delta <= -0.12 (the start_codon
#      noise floor), start codon present at REF (>= 0.3).
#   7. Regulatory, UTR, polyA and CTCF rules (tiers 2 and 4) now require a
#      non-coding position (REF_BED_ORF <= 0.5). Inside coding sequence they
#      fired mostly on missense variants with no regulatory rationale (in the
#      SNV cohort 87/118 REGULATORY_CHANGE and 18/21 UTR_CHANGE calls
#      contradicted the rationale; ENHANCER_DESTRUCTION was 44% pathogenic).
#   8. No stop-gain rule: a stop_codon gain inside the ORF (176 SNVs, 85%
#      pathogenic) is mostly missense (27% nonsense; it finds 2.4% of nonsense
#      SNVs). Start/stop-codon changes go to the tier-4 CODON_CHANGE catch-all.
#   9. Tier-4 catch-all thresholds = benign-SNV 99th percentile of |delta| per
#      element (floor 0.08); tier 4 now lists splice/exon evidence first.
#      ORF_CHANGE dropped (primary calls at background); CODON_CHANGE added.
#  10. Removed as redundant (never or almost never primary):
#      RECIPROCAL_EXON_GAIN_INTRON_LOSS, RECIPROCAL_EXON_LOSS_INTRON_GAIN,
#      INTRON_RETENTION, CRYPTIC_ORF_GAIN_WITH_INTRON_LOSS,
#      GENE_ARCHITECTURE_DISRUPTION, LNCRNA_DISRUPTION, CODING_LOSS.
#  11. ACCESSIBILITY_LOSS / ACCESSIBILITY_GAIN (tier 2, non-coding only):
#      LFC_max_abs_DNase beyond +-1.1 (benign-SNV 99th percentile of |LFC| 1.08;
#      set from benign ClinVar SNVs only). On the MPRA validation set the predicted
#      direction matches the measured expression effect for 84% of 359 variants
#      above the threshold (majority-sign baseline 69%). The MPRA later informed
#      changes 14 and 26 and the choice to keep 1.1, so it is not an independent
#      test of those.
#  12. EXONIC_REGULATORY_ELEMENT_LOSS / _GAIN (tier 4, after the splice/exon/
#      intron/codon catch-alls; split by direction in change 14): regulatory-element changes inside the predicted ORF
#      keep a separately named hypothesis instead of being dropped; it never
#      displaces a splice or exon call. ClinVar rationales do not name
#      regulation for these variants.
#  13. NT_Tags (annotations, never the primary call): replicate-consistent
#      GTEx RNA-coverage changes - RNA_LOSS_BROAD, RNA_LOSS_MULTI_TISSUE[...],
#      RNA_LOSS_TISSUE_SPECIFIC[...] and RNA_GAIN_TISSUE_SPECIFIC[...]. The tissues named are where the
#      change is predicted and often differ from the gene's main tissue;
#      EXPR_top_tissues gives where the locus is expressed. A tissue whose
#      change cannot be measured (both alleles saturated) is listed in the tag
#      as 'not testable'; REF saturated with ALT below the ceiling counts as a
#      loss of at least the bounded size (and the reverse for gains).
#  14. Tier-4 regulatory labels are directional: REGULATORY_ELEMENT_LOSS / _GAIN
#      (outside the ORF) and EXONIC_REGULATORY_ELEMENT_LOSS / _GAIN (inside it),
#      by the sign of the largest regulatory-element delta. The direction is the
#      element's, not expression's. On the MPRA validation set (tier-4-only calls),
#      expression fell for 85% of 99 LOSS calls and rose for 40% of 111 GAIN
#      calls (base rates 72% / 28%; with the floor-scaled sign of change 22):
#      the sign is informative, but a GAIN call usually still lowers expression.
#      DNase (change 11) is the validated expression direction.
#  15. UTR5_DISRUPTION / UTR3_DISRUPTION fire on a UTR loss on either strand.
#      The + / - labels are the gene's strand (near the start codon, + strand
#      genes have REF 5UTR+ 0.55 vs 5UTR- 0.10; - strand genes 0.12 vs 0.42),
#      so v1's "5UTR- >= +0.15" counted a minus-strand UTR gain as disruption.
#  16. Tier-1 order: the specific splice rules (exonization, intronization,
#      exon skipping) come before the generic SPLICE_SITE_WEAKENED, which had
#      pre-empted 22 donor-loss-with-intronization and 2 exon-skipping SNVs.
#  17. SPLICE_INDUCED_INTRON_RETENTION renamed SPLICE_INDUCED_INTRONIZATION. The
#      rule tests intron gain with donor loss; for its 183 SNVs the exon score
#      falls (median -0.44, 99% negative) at an exonic position (REF exon 0.73):
#      the exon end is read as intron, the opposite of retention. Their ClinVar
#      rationales mention exon skipping in 35%, intron retention in 1.5%. (v1's
#      INTRON_RETENTION, exon down with intron up, had the same problem; change 10.)
#  18. SPLICE_INDUCED_EXONIZATION requires a splice-site change at the variant
#      (SPLICE_max_abs_delta >= 0.08). Without one its SNV calls sat at
#      background (25 SNVs, 48% pathogenic, vs 80% of the 40 with one). On
#      MFASS this moves 8 calls to EXON_CHANGE; 5 of them are exon-skipping
#      variants, i.e. the opposite of the exon gain the label claimed.
#  19. CRYPTIC_ORF_GAIN requires a non-coding position: 16-19% of its calls were
#      already inside the predicted ORF, so no ORF was created.
#  20. The coding-context guards fail when REF_BED_ORF is missing. Before, a
#      missing value read as 0, i.e. "outside the ORF", so regulatory rules
#      could fire on a missense variant with no context.
#  21. FRAMESHIFT also covers frameshift indels inside the predicted ORF that the
#      PTC table lacks (PTC_in_table = 0): 281 ClinVar indels (97% pathogenic)
#      now get FRAMESHIFT; 168 of them had no call at all.
#  22. REG_dominant_sign compares the five elements on one scale (|delta| /
#      noise floor) instead of raw |delta| (the floors differ: 0.11 vs 0.08).
#  23. Descriptions claim no more than the test: SPLICE_SITE_DESTROYED (not
#      necessarily canonical: 34% of acceptor calls have REF < 0.5),
#      STOP_CODON_DISRUPTION (stop loss; read-through is possible, not shown),
#      PROMOTER/ENHANCER_DESTRUCTION (a drop of 0.2; 25% keep over half the
#      score), REGULATORY_GAIN (no "ectopic expression": element gains raised
#      MPRA expression for 40%), ABERRANT_EXON_INCLUSION (35-40% exonic at REF).
#  24. SPLICE_INDUCED_INTRONIZATION accepts an acceptor loss as well as a donor
#      loss (SPLICE_min_delta <= -0.1). The same pattern at the exon start (16
#      SNVs, 94% pathogenic, exon score falling in all) was labelled by generic
#      rules (constitutive-exon loss, weakened site, exon loss).
#  25. Descriptions: CRYPTIC_EXON_INCLUSION (88-96% of these positions were not
#      alternative exons at REF, mostly intronic: a cryptic exon, not a normally
#      skipped one); CTCF_BOUNDARY_DISRUPTION (REF CTCF median 0.35-0.42; a
#      boundary role is not tested); UTR5/UTR3_DISRUPTION (rarely the call; not
#      validated in the ClinVar cohort).
#  26. PROMOTER_DESTRUCTION / ENHANCER_DESTRUCTION / REGULATORY_GAIN do not
#      fire when DNase accessibility moves strongly the other way (|LFC| >= 1.1,
#      opposite sign); ACCESSIBILITY_* then takes the call. On the MPRA, when
#      both fire DNase gives the measured direction more often (0.89 vs 0.81),
#      and in all 3 conflicts. Without DNase data the guard passes.
#  27. Caveats follow the ClinVar evidence, judged against the background of
#      the rule's context (non-coding SNVs 17% pathogenic, in-ORF 57%): rules
#      with fewer than 10 calls or no enrichment say "not validated in the
#      ClinVar cohort" (now also REGULATORY_GAIN, 5 SNVs, none pathogenic, and
#      ABERRANT_EXON_INCLUSION, 4 SNVs). ACCESSIBILITY_* say their direction
#      was checked on an MPRA (ClinVar: LOSS 10 calls, 40% pathogenic; GAIN 15,
#      20%).
#
# Considered and rejected (data in calibrate_rule_thresholds.py / review notes):
#   * Expression as mechanism rules (kept as NT_Tags, change 13). RNA loss at the variant
#     base tracks exon definition (rho 0.33 with D_BED_exon for SNVs, 0.59 for
#     indels): 85% of SNV calls already carry a BED exon/splice signal, and the
#     rest sit at background. Per-tissue "restricted change" calls were dominated
#     by single noisy tracks (bone marrow); requiring all replicates of a tissue
#     to agree fixes most of this, but the tissue named still often differs from
#     the gene's tissue, so these are tags, not mechanisms.
#   * START_LOSS guard on REF_BED_start_codon: ~11% of calls are not at a MANE
#     start codon (some internal Met), but a REF guard that removes them also
#     removes true start losses (REF >= 0.4: 27 -> 9 non-start, 217 -> 192 true).
#   * Start-proximal NMD escape (PTC < 150 nt into the CDS): ClinVar rationales
#     mention escape for 2-6% of these, the same as other NMD-predicted PTCs.
#   * CAGE and histone-mark rules: CAGE deltas are as wide in benign as in
#     pathogenic SNVs (benign 1st-99th percentile of median log2FC -2.5..1.8) and
#     its P/B signal tracks locus expression, not the variant; on the MPRA only
#     DNase (rho 0.44) and the repressive H3K27me3 (rho -0.25) track measured
#     effects, active marks and CAGE do not. DNase is used for non-coding
#     variants (change 11); TF ChIP-seq tracks were never extracted.
#   * Letting specific tier-1 consequences outrank tier 0 (e.g. intronization
#     over SPLICE_SITE_DESTROYED, 148 SNVs): kept as is. Tiers rank the certainty
#     of the event, and the consequence stays in NT_All_Mechanisms.
#   * An intron-retention rule in the retention direction (donor loss with the
#     intron score falling): 24 SNVs, and no rationale among them mentions
#     retention (0.3% of all splice rationales do).
#   * Separate noise floors for indels: benign non-frameshift indels exceed the
#     SNV floors 2-5x more often (exon, intron, ORF, constitutive exon), but
#     there are only 181 of them, and indel catch-all calls are 83% pathogenic
#     vs 61% for non-frameshift indels. The SNV floors are kept.
#   * Lower tier-5 thresholds (benign 99th percentile: KL_max 0.85, embedding
#     0.032): 4 more calls among otherwise uncalled non-frameshift indels, all
#     benign.
#   * Bounding one-sided DNase saturation (REF stored as 1.0, ALT below), as
#     done for the RNA tags: 7.9% of SNVs have such a track, but no call,
#     threshold or direction changes, so the skip (as in lfc_from_deltas.py)
#     is kept.
#   * A DNase threshold from non-coding benign SNVs only (p99 1.13 vs 1.08 for
#     all): 31 fewer of 359 MPRA calls, direction agreement 0.832 vs 0.838.
#   * A presence guard on always_on_exon for EXON_SKIPPING_INDUCED and
#     CONSTITUTIVE_EXON_LOSS: calls with REF < 0.5 are as pathogenic (0.82-1.00)
#     and sit in exons at REF (84-100%).
#   * Regulatory/UTR catch-alls before the splice/exon ones in tier 4: where a
#     splice/exon catch-all wins, the variants are 41-100% pathogenic, vs 15-62%
#     for the regulatory/UTR calls themselves.
#   * Noise floors were recomputed from the benign SNVs: all 21 match.

# Benign-SNV 99th percentile of |D_BED_x| (n=18,724), rounded up, floor 0.08.
NOISE_FLOOR = {
    "protein_coding_gene": 0.08, "lncRNA": 0.08, "exon": 0.10, "intron": 0.09,
    "splice_donor": 0.08, "splice_acceptor": 0.08, "CTCF-bound": 0.08,
    "polyA_signal": 0.08, "enhancer_Tissue_specific": 0.11,
    "enhancer_Tissue_invariant": 0.08, "promoter_Tissue_specific": 0.08,
    "promoter_Tissue_invariant": 0.08, "5UTR+": 0.08, "5UTR-": 0.08,
    "3UTR+": 0.08, "3UTR-": 0.08, "skipped_exon": 0.09, "always_on_exon": 0.09,
    "start_codon": 0.12, "stop_codon": 0.08, "ORF": 0.10,
}

# Coding-context guards; a missing REF_BED_ORF fails both (change 20).
_NONCODING = ("REF_BED_ORF", 0.5, "negative")  # REF_BED_ORF <= 0.5
_IN_ORF = ("REF_BED_ORF", 0.5, "positive")     # REF_BED_ORF >= 0.5


def _c(feature, threshold, direction, **extra):
    cond = {"feature": feature, "threshold": threshold, "direction": direction}
    cond.update(extra)
    return cond


def _any_change(*elements):
    return [_c(f"D_BED_{e}", NOISE_FLOOR[e], "any") for e in elements]


SHARED_RULES = {
    # ---------------------------------------------------------------- TIER 0
    "SPLICE_SITE_DESTROYED": {
        "primary": [
            _c("D_BED_splice_donor", -0.2, "negative"),
            _c("D_BED_splice_acceptor", -0.2, "negative"),
        ],
        "secondary": [],
        "description": "Loss of a predicted splice donor or acceptor site (score drop >= 0.2)",
        "priority": 0,
    },
    "START_LOSS": {
        "primary": [_c("D_BED_start_codon", -0.15, "negative")],
        "secondary": [],
        "description": "Loss of a predicted translation start codon",
        "priority": 0,
    },
    "STOP_CODON_DISRUPTION": {
        "primary": [_c("D_BED_stop_codon", -0.2, "negative")],
        "secondary": [],
        "description": "Loss of a predicted stop codon (possible read-through; rare; not validated in the "
                       "ClinVar cohort)",
        "priority": 0,
    },
    # ---------------------------------------------------------------- TIER 1
    "CRYPTIC_SPLICE_GAIN": {
        "primary": [
            _c("D_BED_splice_donor", 0.2, "positive"),
            _c("D_BED_splice_acceptor", 0.2, "positive"),
        ],
        "secondary": [],
        "description": "Creation of new cryptic splice site",
        "priority": 1,
    },
    "SPLICE_INDUCED_EXONIZATION": {
        "primary": [_c("D_BED_exon", 0.15, "positive")],
        "secondary": [_c("D_BED_intron", -0.1, "negative"), _c("SPLICE_max_abs_delta", 0.08, "positive")],
        "description": "Sequence at the variant gains exon identity with intron loss, with a splice-site "
                       "change (candidate pseudoexon or exon extension)",
        "priority": 1,
    },
    "SPLICE_INDUCED_INTRONIZATION": {
        "primary": [_c("D_BED_intron", 0.2, "positive")],
        "secondary": [_c("SPLICE_min_delta", -0.1, "negative")],
        "description": "Splice donor or acceptor weakened and the variant position read as intron (exon "
                       "edge lost: predicted exon skipping or use of a cryptic splice site)",
        "priority": 1,
    },
    "EXON_SKIPPING_INDUCED": {
        "primary": [_c("D_BED_skipped_exon", 0.15, "positive")],
        "secondary": [_c("D_BED_always_on_exon", -0.1, "negative")],
        "description": "Constitutive exon shifts toward a skipped (alternative) exon",
        "priority": 1,
    },
    "SPLICE_SITE_WEAKENED": {
        "primary": [
            _c("D_BED_splice_donor", -0.08, "negative", ref_min=0.5),
            _c("D_BED_splice_acceptor", -0.08, "negative", ref_min=0.5),
        ],
        "secondary": [],
        "description": "Weakening of a splice donor/acceptor predicted present at REF (drop beyond benign noise)",
        "priority": 1,
    },
    "CONSTITUTIVE_EXON_LOSS": {
        "primary": [_c("D_BED_always_on_exon", -0.2, "negative")],
        "secondary": [],
        "description": "Loss of constitutively included exon",
        "priority": 1,
    },
    "EXON_LOSS": {
        "primary": [_c("D_BED_exon", -0.15, "negative")],
        "secondary": [],
        "description": "Loss of exon identity (predicted skipping or intronization)",
        "priority": 1,
    },
    "ORF_DISRUPTION": {
        "primary": [_c("D_BED_ORF", -0.2, "negative")],
        "secondary": [],
        "description": "Disruption of open reading frame",
        "priority": 1,
    },
    "CRYPTIC_EXON_INCLUSION": {
        "primary": [_c("D_BED_skipped_exon", 0.2, "positive")],
        "secondary": [_c("D_BED_exon", 0.1, "positive")],
        "description": "Variant position, mostly intronic, gains alternative-exon identity (candidate "
                       "cryptic exon inclusion)",
        "priority": 1,
    },
    # ---------------------------------------------------------------- TIER 2
    "START_CODON_WEAKENED": {
        "primary": [_c("D_BED_start_codon", -0.12, "negative", ref_min=0.3)],
        "secondary": [],
        "description": "Weakening of a start codon predicted present at REF (smaller than START_LOSS)",
        "priority": 2,
    },
    "PROMOTER_DESTRUCTION": {
        "primary": [
            _c("D_BED_promoter_Tissue_specific", -0.2, "negative"),
            _c("D_BED_promoter_Tissue_invariant", -0.2, "negative"),
        ],
        "secondary": [_c(*_NONCODING, missing="fail"), _c("LFC_max_abs_DNase", 1.1, "negative")],
        "description": "Predicted promoter element lost or strongly reduced (score drop >= 0.2) outside the "
                       "predicted ORF, unless DNase rises strongly (not validated in the ClinVar cohort)",
        "priority": 2,
    },
    "ENHANCER_DESTRUCTION": {
        "primary": [
            _c("D_BED_enhancer_Tissue_specific", -0.2, "negative"),
            _c("D_BED_enhancer_Tissue_invariant", -0.2, "negative"),
        ],
        "secondary": [_c(*_NONCODING, missing="fail"), _c("LFC_max_abs_DNase", 1.1, "negative")],
        "description": "Predicted enhancer element lost or strongly reduced (score drop >= 0.2) outside the "
                       "predicted ORF, unless DNase rises strongly (not validated in the ClinVar cohort)",
        "priority": 2,
    },
    "REGULATORY_GAIN": {
        "primary": [
            _c("D_BED_enhancer_Tissue_specific", 0.2, "positive"),
            _c("D_BED_promoter_Tissue_specific", 0.2, "positive"),
            _c("D_BED_enhancer_Tissue_invariant", 0.2, "positive"),
            _c("D_BED_promoter_Tissue_invariant", 0.2, "positive"),
        ],
        "secondary": [_c(*_NONCODING, missing="fail"), _c("LFC_max_abs_DNase", -1.1, "positive")],
        "description": "Predicted enhancer/promoter element gained (score rise >= 0.2) outside the predicted "
                       "ORF, unless DNase falls strongly (element direction; does not imply higher expression; not "
                       "validated in the ClinVar cohort)",
        "priority": 2,
    },
    "ACCESSIBILITY_LOSS": {
        "primary": [_c("LFC_max_abs_DNase", -1.1, "negative")],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Predicted loss of chromatin accessibility (DNase) outside the predicted ORF "
                       "(candidate loss of TF binding / regulatory activity; direction checked on an MPRA, "
                       "rare in ClinVar)",
        "priority": 2,
    },
    "ACCESSIBILITY_GAIN": {
        "primary": [_c("LFC_max_abs_DNase", 1.1, "positive")],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Predicted gain of chromatin accessibility (DNase) outside the predicted ORF "
                       "(candidate new TF binding / regulatory activity; direction checked on an MPRA, "
                       "rare in ClinVar)",
        "priority": 2,
    },
    "UTR5_DISRUPTION": {
        "primary": [
            _c("D_BED_5UTR+", -0.15, "negative"),
            _c("D_BED_5UTR-", -0.15, "negative"),
        ],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Loss of 5' UTR identity (either strand) outside the predicted ORF (rare; not "
                       "validated in the ClinVar cohort)",
        "priority": 2,
    },
    "UTR3_DISRUPTION": {
        "primary": [
            _c("D_BED_3UTR+", -0.15, "negative"),
            _c("D_BED_3UTR-", -0.15, "negative"),
        ],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Loss of 3' UTR identity (either strand) outside the predicted ORF (rare; not "
                       "validated in the ClinVar cohort)",
        "priority": 2,
    },
    "POLYA_SIGNAL_LOSS": {
        "primary": [_c("D_BED_polyA_signal", -0.15, "negative")],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Loss of polyadenylation signal (not validated in the ClinVar cohort)",
        "priority": 2,
    },
    "CTCF_BOUNDARY_DISRUPTION": {
        "primary": [_c("D_BED_CTCF-bound", -0.15, "negative")],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Predicted CTCF-bound site weakened (score drop >= 0.15) outside the predicted ORF; a "
                       "boundary/insulator role is not tested (not validated in the ClinVar cohort)",
        "priority": 2,
    },
    # ---------------------------------------------------------------- TIER 3
    "CRYPTIC_ORF_GAIN": {
        "primary": [_c("D_BED_ORF", 0.2, "positive")],
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "Cryptic open reading frame created at a position outside the predicted ORF",
        "priority": 3,
    },
    "ABERRANT_EXON_INCLUSION": {
        "primary": [_c("D_BED_always_on_exon", 0.2, "positive")],
        "secondary": [_c("D_BED_intron", -0.1, "negative")],
        "description": "Variant position gains constitutive-exon identity with intron loss (aberrant exon "
                       "inclusion; rare; not validated in the ClinVar cohort)",
        "priority": 3,
    },
    # ---------------------------------------------------------------- TIER 4
    # Catch-all: any change beyond the element's benign-SNV 99th percentile.
    # Splice/exon evidence first; regulatory/UTR only outside the predicted ORF.
    "SPLICE_CHANGE": {
        "primary": _any_change("splice_donor", "splice_acceptor"),
        "secondary": [],
        "description": "Splice-site change beyond benign noise",
        "priority": 4,
    },
    "EXON_CHANGE": {
        "primary": _any_change("exon", "always_on_exon", "skipped_exon"),
        "secondary": [],
        "description": "Exon-identity change beyond benign noise",
        "priority": 4,
    },
    "INTRON_CHANGE": {
        "primary": _any_change("intron"),
        "secondary": [],
        "description": "Intron change beyond benign noise",
        "priority": 4,
    },
    "CODON_CHANGE": {
        "primary": _any_change("start_codon", "stop_codon"),
        "secondary": [],
        "description": "Start/stop-codon element change beyond benign noise (not a start-loss or nonsense call)",
        "priority": 4,
    },
    "REGULATORY_ELEMENT_LOSS": {
        "primary": _any_change("enhancer_Tissue_specific", "promoter_Tissue_specific",
                               "enhancer_Tissue_invariant", "promoter_Tissue_invariant", "CTCF-bound"),
        "secondary": [_c(*_NONCODING, missing="fail"), _c("REG_dominant_sign", -1, "negative")],
        "description": "Regulatory element predicted weaker (largest promoter/enhancer/CTCF change is a "
                       "loss) beyond benign noise, outside the predicted ORF (element direction)",
        "priority": 4,
    },
    "REGULATORY_ELEMENT_GAIN": {
        "primary": _any_change("enhancer_Tissue_specific", "promoter_Tissue_specific",
                               "enhancer_Tissue_invariant", "promoter_Tissue_invariant", "CTCF-bound"),
        "secondary": [_c(*_NONCODING, missing="fail"), _c("REG_dominant_sign", 1, "positive")],
        "description": "Regulatory element predicted stronger (largest promoter/enhancer/CTCF change is a "
                       "gain) beyond benign noise, outside the predicted ORF (element direction; does not imply "
                       "higher expression)",
        "priority": 4,
    },
    "UTR_CHANGE": {
        "primary": _any_change("5UTR+", "5UTR-", "3UTR+", "3UTR-"),
        "secondary": [_c(*_NONCODING, missing="fail")],
        "description": "UTR change beyond benign noise, outside the predicted ORF",
        "priority": 4,
    },
    "EXONIC_REGULATORY_ELEMENT_LOSS": {
        "primary": _any_change("enhancer_Tissue_specific", "promoter_Tissue_specific",
                               "enhancer_Tissue_invariant", "promoter_Tissue_invariant", "CTCF-bound"),
        "secondary": [_c(*_IN_ORF, missing="fail"), _c("REG_dominant_sign", -1, "negative")],
        "description": "Regulatory element predicted weaker inside the predicted ORF (exonic regulatory "
                       "element hypothesis; not supported by ClinVar rationales)",
        "priority": 4,
    },
    "EXONIC_REGULATORY_ELEMENT_GAIN": {
        "primary": _any_change("enhancer_Tissue_specific", "promoter_Tissue_specific",
                               "enhancer_Tissue_invariant", "promoter_Tissue_invariant", "CTCF-bound"),
        "secondary": [_c(*_IN_ORF, missing="fail"), _c("REG_dominant_sign", 1, "positive")],
        "description": "Regulatory element predicted stronger inside the predicted ORF (exonic regulatory "
                       "element hypothesis; not supported by ClinVar rationales)",
        "priority": 4,
    },
    "GENE_CHANGE": {
        "primary": _any_change("protein_coding_gene", "lncRNA"),
        "secondary": [],
        "description": "Gene-level change beyond benign noise",
        "priority": 4,
    },
}

# SNVs: no tier 5 in v2 (see change 1).
TIER5_SNP_RULES = {}

# Indel coding consequences derived from allele lengths (+ PTC table), not
# from the model: source "annotation". Appended after the shared rules, so
# within tier 0 they follow splice/start/stop loss, and INFRAME_INDEL comes
# last in tier 1.
INDEL_CODING_RULES = {
    "FRAMESHIFT_NMD": {
        "primary": [_c("NMD_predicted", 1, "positive")],
        "secondary": [_c("FS_frameshift", 1, "positive")],
        "description": "Frameshift in the MANE CDS; PTC expected to trigger NMD (50-nt rule)",
        "priority": 0,
        "source": "annotation",
    },
    "FRAMESHIFT_NMD_ESCAPE": {
        "primary": [_c("NMD_escape", 1, "positive")],
        "secondary": [_c("FS_frameshift", 1, "positive")],
        "description": "Frameshift in the MANE CDS; PTC expected to escape NMD "
                       "(truncated or C-terminally altered/extended protein)",
        "priority": 0,
        "source": "annotation",
    },
    "FRAMESHIFT": {
        "primary": [_c("FS_frameshift", 1, "positive")],
        "secondary": [_c(*_IN_ORF, missing="fail"), _c("PTC_in_table", 0, "negative")],
        "description": "Frameshift (length change not a multiple of 3) inside the predicted ORF, for indels "
                       "whose NMD status is unknown (not in the PTC table, or no table supplied)",
        "priority": 0,
        "source": "annotation",
    },
    "INFRAME_INDEL": {
        "primary": [_c("FS_inframe", 1, "positive")],
        "secondary": [_c(*_IN_ORF, missing="fail")],
        "description": "In-frame insertion/deletion inside the predicted ORF (protein length change)",
        "priority": 1,
        "source": "annotation",
    },
}

TIER5_INDEL_RULES = {
    "SEQUENCE_MODEL_DISRUPTED": {
        "primary": [
            _c("MLM_KL_max", 2.0, "positive"),
            _c("EMB_cosine_dist", 0.15, "positive"),
        ],
        "secondary": [],
        "description": "MLM output distribution or embedding strongly altered by the indel",
        "priority": 5,
    },
}


def rules(variant_type="snp"):
    """Rule set v2 for "snp" or "indel": mechanism name -> rule (a deep copy, in check order)."""
    vt = variant_type.strip().lower()
    if vt not in ("snp", "indel"):
        raise ValueError(f"Unknown variant_type '{variant_type}'. Use 'snp' or 'indel'.")
    logic = dict(SHARED_RULES)
    if vt == "snp":
        logic.update(TIER5_SNP_RULES)
    else:
        logic.update(INDEL_CODING_RULES)
        logic.update(TIER5_INDEL_RULES)
    return copy.deepcopy(logic)
