"""
NT mechanism assignment: deterministic rules from NTv3 predictions to named
mechanism hypotheses.

Two rule sets are defined:
  v1  the rules published in the MAGI paper (Supplementary Table S1), frozen below; the default
  v2  opt-in (ruleset="v2"); defined in nt_rules_v2.py (rules, change log from v1,
      rejected alternatives)

The default stays v1 here because the paper and its supplement report the published rules.

Feature scales (sigmoid or not) are documented in FEATURE_SCALES (section 1c).
"""
import copy
import importlib.util
import warnings
from pathlib import Path

import pandas as pd
import numpy as np

# =============================================================================
# 1. HYPOTHESIS LOGIC — FLAT THRESHOLDS, NO STRENGTH TIERS
# =============================================================================
# 
# Design principles:
#   - Single low threshold per feature (captures more variants)
#   - No WEAK_* categories — every mechanism is either matched or not
#   - Priority still determines which mechanism "wins" as primary
#   - OR logic for primary conditions, AND logic for secondary
#   - Secondary conditions use even lower thresholds (supportive evidence)
#   - Tiers 0–4: shared across SNP and INDEL (D_BED_* features)
#   - Tier 5: variant-type-specific MLM / embedding signals

# =============================================================================
# 1a. SHARED FEATURE-LEVEL LOGIC (Tiers 0–4)
# =============================================================================

_SHARED_LOGIC = {
    # ==========================================================================
    # TIER 0: DEFINITIVE LOSS-OF-FUNCTION (Priority 0)
    # ==========================================================================
    
    "SPLICE_SITE_DESTROYED": {
        "primary": [
            {"feature": "D_BED_splice_donor", "threshold": -0.2, "direction": "negative"},
            {"feature": "D_BED_splice_acceptor", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Loss of canonical splice donor or acceptor site",
        "priority": 0
    },
    
    "START_LOSS": {
        "primary": [
            {"feature": "D_BED_start_codon", "threshold": -0.15, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Loss of translation initiation codon",
        "priority": 0
    },
    
    "STOP_CODON_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_stop_codon", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Disruption of stop codon causing read-through",
        "priority": 0
    },

    # ==========================================================================
    # TIER 1: SPLICE & EXON MECHANISMS (Priority 1)
    # ==========================================================================
    
    "CRYPTIC_SPLICE_GAIN": {
        "primary": [
            {"feature": "D_BED_splice_donor", "threshold": 0.2, "direction": "positive"},
            {"feature": "D_BED_splice_acceptor", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Creation of new cryptic splice site",
        "priority": 1
    },
    
    "SPLICE_INDUCED_EXONIZATION": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_intron", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Intronic sequence included as coding exon via splice disruption",
        "priority": 1
    },
    
    "SPLICE_INDUCED_INTRON_RETENTION": {
        "primary": [
            {"feature": "D_BED_intron", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_splice_donor", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Intron retention due to splice site weakening",
        "priority": 1
    },
    
    "EXON_SKIPPING_INDUCED": {
        "primary": [
            {"feature": "D_BED_skipped_exon", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_always_on_exon", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Induction of exon skipping",
        "priority": 1
    },
    
    "CONSTITUTIVE_EXON_LOSS": {
        "primary": [
            {"feature": "D_BED_always_on_exon", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Loss of constitutively included exon",
        "priority": 1
    },
    
    "EXON_LOSS": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Loss of exon identity",
        "priority": 1
    },
    
    "CODING_LOSS": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": -0.15, "direction": "negative"}
        ],
        "secondary": [
            {"feature": "D_BED_ORF", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Loss of coding exon identity with ORF disruption",
        "priority": 1
    },
    
    "ORF_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_ORF", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Disruption of open reading frame",
        "priority": 1
    },
    
    "CRYPTIC_EXON_INCLUSION": {
        "primary": [
            {"feature": "D_BED_skipped_exon", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_exon", "threshold": 0.1, "direction": "positive"}
        ],
        "description": "Inclusion of cryptic/normally-skipped exon into transcript",
        "priority": 1
    },

    # ==========================================================================
    # TIER 2: REGULATORY & UTR (Priority 2)
    # ==========================================================================
    
    "START_LOSS_WITH_UTR_EXTENSION": {
        "primary": [
            {"feature": "D_BED_start_codon", "threshold": -0.1, "direction": "negative"}
        ],
        "secondary": [
            {"feature": "D_BED_5UTR+", "threshold": 0.1, "direction": "positive"}
        ],
        "description": "Start codon loss with consequent 5'UTR extension",
        "priority": 2
    },
    
    "START_LOSS_WITH_ORF_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_start_codon", "threshold": -0.1, "direction": "negative"}
        ],
        "secondary": [
            {"feature": "D_BED_ORF", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Start codon loss with downstream ORF disruption",
        "priority": 2
    },
    
    "PROMOTER_DESTRUCTION": {
        "primary": [
            {"feature": "D_BED_promoter_Tissue_specific", "threshold": -0.2, "direction": "negative"},
            {"feature": "D_BED_promoter_Tissue_invariant", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Destruction of promoter element",
        "priority": 2
    },
    
    "ENHANCER_DESTRUCTION": {
        "primary": [
            {"feature": "D_BED_enhancer_Tissue_specific", "threshold": -0.2, "direction": "negative"},
            {"feature": "D_BED_enhancer_Tissue_invariant", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Destruction of enhancer element",
        "priority": 2
    },
    
    "REGULATORY_GAIN": {
        "primary": [
            {"feature": "D_BED_enhancer_Tissue_specific", "threshold": 0.2, "direction": "positive"},
            {"feature": "D_BED_promoter_Tissue_specific", "threshold": 0.2, "direction": "positive"},
            {"feature": "D_BED_enhancer_Tissue_invariant", "threshold": 0.2, "direction": "positive"},
            {"feature": "D_BED_promoter_Tissue_invariant", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Gain of regulatory element (potential ectopic expression)",
        "priority": 2
    },
    
    "UTR5_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_5UTR+", "threshold": -0.15, "direction": "negative"},
            {"feature": "D_BED_5UTR-", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Disruption of 5' UTR structure or regulation",
        "priority": 2
    },
    
    "UTR3_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_3UTR+", "threshold": -0.15, "direction": "negative"},
            {"feature": "D_BED_3UTR-", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Disruption of 3' UTR structure or regulation",
        "priority": 2
    },
    
    "POLYA_SIGNAL_LOSS": {
        "primary": [
            {"feature": "D_BED_polyA_signal", "threshold": -0.15, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Loss of polyadenylation signal",
        "priority": 2
    },
    
    "CTCF_BOUNDARY_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_CTCF-bound", "threshold": -0.15, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Disruption of CTCF binding / chromatin boundary element",
        "priority": 2
    },

    # ==========================================================================
    # TIER 3: COMPLEX / RECIPROCAL CHANGES (Priority 3)
    # ==========================================================================
    
    "CRYPTIC_ORF_GAIN": {
        "primary": [
            {"feature": "D_BED_ORF", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Creation of cryptic open reading frame",
        "priority": 3
    },
    
    "CRYPTIC_ORF_GAIN_WITH_INTRON_LOSS": {
        "primary": [
            {"feature": "D_BED_ORF", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_intron", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "ORF gain with intron loss — likely splice-induced exonization",
        "priority": 3
    },
    
    "ABERRANT_EXON_INCLUSION": {
        "primary": [
            {"feature": "D_BED_always_on_exon", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_intron", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Aberrant inclusion of intronic sequence as constitutive exon",
        "priority": 3
    },
    
    "INTRON_RETENTION": {
        "primary": [
            {"feature": "D_BED_intron", "threshold": 0.2, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_exon", "threshold": -0.1, "direction": "negative"}
        ],
        "description": "Retention of intron in mature transcript",
        "priority": 3
    },
    
    "RECIPROCAL_EXON_GAIN_INTRON_LOSS": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [
            {"feature": "D_BED_intron", "threshold": -0.15, "direction": "negative"}
        ],
        "description": "Exon gain with reciprocal intron loss (exonization)",
        "priority": 3
    },
    
    "RECIPROCAL_EXON_LOSS_INTRON_GAIN": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": -0.15, "direction": "negative"}
        ],
        "secondary": [
            {"feature": "D_BED_intron", "threshold": 0.15, "direction": "positive"}
        ],
        "description": "Exon loss with reciprocal intron gain (intronization)",
        "priority": 3
    },
    
    "GENE_ARCHITECTURE_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_protein_coding_gene", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Disruption of overall gene architecture",
        "priority": 3
    },
    
    "LNCRNA_DISRUPTION": {
        "primary": [
            {"feature": "D_BED_lncRNA", "threshold": -0.2, "direction": "negative"}
        ],
        "secondary": [],
        "description": "Disruption of lncRNA",
        "priority": 3
    },

    # ==========================================================================
    # TIER 4: CATCH-ALL — any D_BED signal above noise floor (Priority 4)
    # ==========================================================================
    
    "SPLICE_CHANGE": {
        "primary": [
            {"feature": "D_BED_splice_donor", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_splice_acceptor", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in splice site signal",
        "priority": 4
    },
    
    "REGULATORY_CHANGE": {
        "primary": [
            {"feature": "D_BED_enhancer_Tissue_specific", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_promoter_Tissue_specific", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_enhancer_Tissue_invariant", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_promoter_Tissue_invariant", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in regulatory element",
        "priority": 4
    },
    
    "EXON_CHANGE": {
        "primary": [
            {"feature": "D_BED_exon", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_always_on_exon", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_skipped_exon", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in exon identity",
        "priority": 4
    },
    
    "ORF_CHANGE": {
        "primary": [
            {"feature": "D_BED_ORF", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in ORF",
        "priority": 4
    },
    
    "INTRON_CHANGE": {
        "primary": [
            {"feature": "D_BED_intron", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in intron signal",
        "priority": 4
    },
    
    "UTR_CHANGE": {
        "primary": [
            {"feature": "D_BED_5UTR+", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_5UTR-", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_3UTR+", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_3UTR-", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in UTR signal",
        "priority": 4
    },
    
    "GENE_CHANGE": {
        "primary": [
            {"feature": "D_BED_protein_coding_gene", "threshold": 0.08, "direction": "any"},
            {"feature": "D_BED_lncRNA", "threshold": 0.08, "direction": "any"}
        ],
        "secondary": [],
        "description": "Detectable change in gene-level signal",
        "priority": 4
    },
}


# =============================================================================
# 1b. VARIANT-TYPE-SPECIFIC TIER 5 (MLM / Embedding fallbacks)
# =============================================================================
#
# These fire only when no D_BED feature-level annotation matched (Tiers 0–4).
#
# SNP signals:
#   LLR = log(P(ALT)/P(REF))          — primary constraint signal
#   MLM_Prior = P(REF)                 — model confidence in reference allele
#
# INDEL signals:
#   MLM_logprob_delta = logP(ALT) - logP(REF)  — analogous to SNP LLR
#   MLM_KL_max = max KL divergence across window — distributional disruption
#   EMB_cosine_dist = cosine distance between ref/alt embeddings — representation disruption

_TIER5_SNP = {
    # Primary: LLR ≤ -1.0 (ALT ~2.7x less likely than REF)
    # Secondary: MLM_Prior ≥ 0.3 (model was reasonably confident about REF)
    # Together: "the model was confident about REF and strongly prefers it over ALT"
    "SEQUENCE_CONSTRAINED": {
        "primary": [
            {"feature": "LLR", "threshold": -1.0, "direction": "negative"}
        ],
        "secondary": [
            {"feature": "MLM_Prior", "threshold": 0.3, "direction": "positive"}
        ],
        "description": "Position under sequence constraint — MLM confident in REF and strongly prefers it over ALT",
        "priority": 5
    },
}

_TIER5_INDEL = {
    # Primary (OR): logprob delta or KL divergence catches disruption
    #   MLM_logprob_delta ≤ -1.0 : direct analog of SNP LLR
    #   MLM_KL_max ≥ 2.0 : distributional disruption even if per-position logprobs look OK
    "SEQUENCE_CONSTRAINED": {
        "primary": [
            {"feature": "MLM_logprob_delta", "threshold": -1.0, "direction": "negative"},
            {"feature": "MLM_KL_max", "threshold": 2.0, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Sequence under constraint — MLM probability or distributional disruption detected",
        "priority": 5
    },
    
    # Separate mechanism: embedding-space disruption
    # Catches cases where probability-space metrics look fine but the internal
    # representation is substantially altered — a different modality of signal.
    "EMBEDDING_DISRUPTED": {
        "primary": [
            {"feature": "EMB_cosine_dist", "threshold": 0.15, "direction": "positive"}
        ],
        "secondary": [],
        "description": "Embedding-space disruption — MLM internal representation substantially altered by variant",
        "priority": 5
    },
}





# Backwards-compatible aliases: the dicts above are the rule set published in
# the MAGI paper (Supplementary Table S1). They are frozen; do not edit them.
# get_hypothesis_logic() returns deep copies, so callers cannot mutate them.
_V1_SHARED_LOGIC = _SHARED_LOGIC
_V1_TIER5_SNP = _TIER5_SNP
_V1_TIER5_INDEL = _TIER5_INDEL


# =============================================================================
# 1c. FEATURE SCALES — what each rule feature is, and whether it is a sigmoid
# =============================================================================
#
# Verified against the NTv3 post-trained model code (modeling_ntv3_posttrained.py)
# and MAGI's inference.py::to_track_probabilities:
#   * BED head = ClassificationHead -> raw logits of shape (L, 21, 2).
#     NTv3's own tracks pipeline converts them with softmax over the last axis
#     and takes class 1. MAGI instead stores sigmoid(logit[..., 1]), which ignores
#     the class-0 logit. Rule thresholds below are on MAGI's stored scale.
#   * BigWig head = LinearHead ending in F.softplus -> non-negative coverage, NOT
#     logits. MAGI applies a further sigmoid, so stored REF_BW values lie in
#     [0.5, 1) (0.5 = no signal) and saturate to exactly 1.0 in float32 for
#     high coverage (Δ is then forced to 0). No rule uses BigWig tracks; the
#     EXPR_* annotation inverts the sigmoid and drops saturated tracks.

FEATURE_SCALES = {
    "D_BED_": "sigmoid-probability delta in [-1, 1]: sigmoid(class-1 logit) ALT minus REF",
    "REF_BED_": "sigmoid probability in [0, 1] at the REF allele (presence guard or coding context)",
    "LLR": "not sigmoid; natural-log ratio ln P(ALT)/P(REF) from the MLM softmax at the variant base (unmasked)",
    "MLM_Prior": "not sigmoid; MLM softmax probability of the REF base, [0, 1]",
    "MLM_logprob_delta": "not sigmoid; mean ln P(ALT seq) - ln P(REF seq) over the indel span, nats",
    "MLM_KL_max": "not sigmoid; max KL(alt || ref) over the indel span, nats, >= 0",
    "EMB_cosine_dist": "not sigmoid; 1 - cosine similarity of mean final-layer embeddings, [0, 2]",
    "EXPR_lfc_median": "annotation only (not a rule input); median log2((alt+0.1)/(ref+0.1)) of GTEx "
                       "RNA-seq coverage on the native softplus scale (sigmoid inverted), expressed tissues",
    "EXPR_frac_down": "annotation only; fraction [0, 1] of expressed GTEx tissues with log2FC <= -0.5",
    "EXPR_n_tissues": "annotation only; GTEx tissues with native REF coverage >= 0.3, unsaturated",
    "EXPR_ref_tau": "annotation only; tau tissue-specificity [0, 1] of REF log2(coverage+1) across GTEx tissues",
    "EXPR_n_tissues_tested": "annotation only; GTEx tissues with >= 2 expressed (native REF >= 0.3), unsaturated replicates",
    "EXPR_down_tissues": "annotation only; tissues where every tested replicate has log2FC <= -0.5 (pseudocount 0.1)",
    "EXPR_up_tissues": "annotation only; tissues where every tested replicate has log2FC >= +0.5",
    "EXPR_saturated_tissues": "annotation only; expressed tissues whose change cannot be measured "
                              "(fewer than 2 replicates testable because both alleles are saturated)",
    "REG_dominant_sign": "sign (-1, 0, +1) of the promoter/enhancer/CTCF-bound change that is largest "
                         "relative to its noise floor (|delta| / floor); the element's direction, not "
                         "expression's",
    "SPLICE_max_abs_delta": "max(|D_BED_splice_donor|, |D_BED_splice_acceptor|): any splice-site change",
    "SPLICE_min_delta": "min(D_BED_splice_donor, D_BED_splice_acceptor): the larger splice-site loss",
    "LFC_max_abs_DNase": "not sigmoid; signed largest log2 fold change over the DNase-seq tracks, log2(raw+1), "
                         "raw = softplus head output (inference.py LFC_ column; for stored data the sigmoid "
                         "is inverted and saturated tracks are skipped)",
    "FS_frameshift": "1 if (len(alt) - len(ref)) mod 3 != 0 (from allele lengths, not the model)",
    "FS_inframe": "1 if len(alt) != len(ref) and the difference is a multiple of 3",
    "NMD_predicted": "1 if the frameshift is in the PTC table (MANE CDS) and the PTC lies > 50 nt "
                     "upstream of the last exon junction (ptc_distance_vs_signal.py)",
    "NMD_escape": "1 if the frameshift is in the PTC table and its PTC escapes NMD (50-nt rule)",
    "PTC_in_table": "1 if the indel is in the supplied PTC table (its NMD status is known), else 0",
}


def feature_scale(feature):
    """Return the documented scale of a rule feature (prefix match)."""
    if feature in FEATURE_SCALES:
        return FEATURE_SCALES[feature]
    for prefix, text in FEATURE_SCALES.items():
        if prefix.endswith("_") and feature.startswith(prefix):
            return text
    return "undocumented"


# =============================================================================
# 1d. RULE SET v2  (opt-in: ruleset="v2"): defined in nt_rules_v2.py, next to this file
# =============================================================================
# The v2 rules, noise floors, change log from v1 and rejected alternatives are
# in nt_rules_v2.py so they can be read on their own. The engine below applies
# v1 and v2 the same way.

def _load_rules_v2():
    """Load nt_rules_v2.py from this file's directory (also when this module is loaded by path)."""
    path = Path(__file__).resolve().with_name("nt_rules_v2.py")
    spec = importlib.util.spec_from_file_location(f"{__name__}_nt_rules_v2", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rules_v2 = _load_rules_v2()
_NOISE_FLOOR = rules_v2.NOISE_FLOOR
_V2_SHARED_LOGIC = rules_v2.SHARED_RULES
_V2_TIER5_SNP = rules_v2.TIER5_SNP_RULES
_V2_INDEL_CODING = rules_v2.INDEL_CODING_RULES
_V2_TIER5_INDEL = rules_v2.TIER5_INDEL_RULES

RULESETS = ("v1", "v2")
RULESET_DEFAULT = "v1"  # published rules; pass ruleset="v2" for the revised set

# Features whose absence is expected (optional inputs); others trigger a warning.
_OPTIONAL_FEATURES = ("NMD_", "PTC_", "EXPR_", "LFC_", "REG_", "EMB_", "MLM_KL", "MLM_logprob")


# =============================================================================
# 1e. BUILD COMPLETE LOGIC PER VARIANT TYPE
# =============================================================================

def get_hypothesis_logic(variant_type="snp", ruleset=RULESET_DEFAULT):
    """
    Return the full hypothesis logic dict for a variant type and rule set.

    Parameters
    ----------
    variant_type : str
        "snp" or "indel" (case-insensitive).
    ruleset : str
        "v2" (default) or "v1" (the rules published in the MAGI paper).

    Returns
    -------
    dict : mechanism name -> rule (a deep copy). Insertion order breaks
    priority ties.
    """
    vt = variant_type.strip().lower()
    if vt not in ("snp", "indel"):
        raise ValueError(f"Unknown variant_type '{variant_type}'. Use 'snp' or 'indel'.")
    if ruleset == "v1":
        logic = dict(_V1_SHARED_LOGIC)
        logic.update(_V1_TIER5_SNP if vt == "snp" else _V1_TIER5_INDEL)
    elif ruleset == "v2":
        logic = rules_v2.rules(vt)
    else:
        raise ValueError(f"Unknown ruleset '{ruleset}'. Use one of {RULESETS}.")
    return copy.deepcopy(logic)


# =============================================================================
# 1f. DERIVED FEATURES (frameshift, NMD) AND EXPRESSION ANNOTATION
# =============================================================================

_HERE = Path(__file__).resolve().parent
_SAT = 1.0 - 1e-6  # stored sigmoid values at/above this are saturated
_EXPR_ASSAY, _EXPR_DATASET = "RNA-seq", "gtex"
_EXPR_MIN_REF = 0.3      # native coverage needed to call a tissue "expressed"
_EXPR_PSEUDOCOUNT = 0.1
_EXPR_LOSS_LFC = 0.5     # per-tissue loss; median <= -0.5 is beyond benign p1 (-0.42)
_EXPR_TAU_RESTRICTED = 0.3  # 24/28 known tissue-specific/broad genes classified correctly (0.5: 21/28)
_TRUE = {"true", "1", "1.0", "yes"}
_FALSE = {"false", "0", "0.0", "no"}


def _find_default(*relpaths):
    for base in (_HERE, *_HERE.parents[:2]):
        for rel in relpaths:
            p = base / rel
            if p.exists():
                return p
    return None


def default_track_metadata():
    return _find_default(
        "functional_tracks_metadata_human.csv",
        "clinvar_pipeline/data/metadata/functional_tracks_metadata_human.csv",
        "data/metadata/functional_tracks_metadata_human.csv",
    )


def default_ptc_table():
    return _find_default(
        "analyses/figures/ptc_distance/frameshift_ptc_distances.csv",
        "figures/ptc_distance/frameshift_ptc_distances.csv",
    )


def _native_from_sigmoid(p):
    """Invert MAGI's sigmoid on the softplus BigWig output: y = logit(p), p in [0.5, 1)."""
    p = np.clip(p, 0.5, _SAT)
    return np.log(p / (1.0 - p))


def _variant_key(df):
    chrom = df["chrom"].astype(str).str.replace(r"^chr", "", regex=True)
    pos = pd.to_numeric(df["pos"], errors="coerce").astype("Int64").astype(str)
    return chrom + ":" + pos + ":" + df["ref"].astype(str).str.upper() + ":" + df["alt"].astype(str).str.upper()


def _to_bool(v):
    s = str(v).strip().lower()
    if s in _TRUE:
        return True
    if s in _FALSE:
        return False
    return None


def compute_expression_features(df, track_metadata):
    """
    Add EXPR_* columns from the GTEx RNA-seq BigWig tracks (annotation, not rules).

    Uses D_BW_<id> and REF_BW_<id>. Summary columns (EXPR_n_tissues,
    EXPR_lfc_median, EXPR_frac_down) average replicates per tissue and drop a
    track when either allele is saturated. The per-tissue calls behind NT_Tags
    (EXPR_n_tissues_tested/_down/_up) keep one-sided saturation as a bounded
    change and list tissues with both alleles saturated in EXPR_saturated_tissues.
    Rows without usable tracks get NaN.
    """
    meta = track_metadata
    if not isinstance(meta, pd.DataFrame):
        meta = pd.read_csv(meta)
    meta = meta.assign(file_id=meta["file_id"].astype(str))
    sel = meta[(meta["assay"] == _EXPR_ASSAY) & (meta["dataset"] == _EXPR_DATASET)]
    ids = [i for i in sel["file_id"]
           if f"D_BW_{i}" in df.columns and f"REF_BW_{i}" in df.columns]
    if not ids:
        for c in ("EXPR_n_tissues", "EXPR_lfc_median", "EXPR_frac_down", "EXPR_ref_tau",
                  "EXPR_n_tissues_tested", "EXPR_n_tissues_down", "EXPR_n_tissues_up"):
            df[c] = np.nan
        df["EXPR_top_tissues"] = df["EXPR_down_tissues"] = df["EXPR_up_tissues"] = ""
        df["EXPR_saturated_tissues"] = ""
        return df

    ref = df[[f"REF_BW_{i}" for i in ids]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    alt = ref + df[[f"D_BW_{i}" for i in ids]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    finite = np.isfinite(ref) & np.isfinite(alt)
    sat_ref = finite & (ref >= _SAT)
    bad = ~finite | sat_ref | (alt >= _SAT)
    y_ref, y_alt = _native_from_sigmoid(ref), _native_from_sigmoid(alt)
    # Ranking/specificity: a saturated REF track is the highest coverage there
    # is, so keep it at the ceiling (dropping it would hide the main tissue).
    y_rank = np.where(np.isfinite(ref), y_ref, np.nan)
    # Fold change: undefined when either allele is saturated.
    y_ref[bad] = np.nan
    y_alt[bad] = np.nan

    tissue_of = sel.set_index("file_id").loc[ids, "tissue"].astype(str).to_numpy()
    tissues = pd.unique(tissue_of)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        t_ref = np.stack([np.nanmean(y_ref[:, tissue_of == t], axis=1) for t in tissues], axis=1)
        t_alt = np.stack([np.nanmean(y_alt[:, tissue_of == t], axis=1) for t in tissues], axis=1)
        t_rank = np.stack([np.nanmean(y_rank[:, tissue_of == t], axis=1) for t in tissues], axis=1)
        lfc = np.log2((t_alt + _EXPR_PSEUDOCOUNT) / (t_ref + _EXPR_PSEUDOCOUNT))
        lfc = np.where(t_ref >= _EXPR_MIN_REF, lfc, np.nan)   # expressed tissues only
        ok = np.isfinite(lfc)                                  # same denominator everywhere
        df["EXPR_n_tissues"] = ok.sum(axis=1)
        df["EXPR_lfc_median"] = np.nanmedian(lfc, axis=1)
        df["EXPR_frac_down"] = np.nanmean(np.where(ok, lfc <= -_EXPR_LOSS_LFC, np.nan), axis=1)
        x = np.log2(np.clip(t_rank, 0, None) + 1.0)
        n_ok = np.isfinite(x).sum(axis=1)
        x_max = np.nanmax(x, axis=1, keepdims=True)
        tau = np.nansum(1.0 - x / x_max, axis=1) / (n_ok - 1)
        # Tissues whose REF tracks are all saturated tie at the ceiling, so their
        # order is unknown; with more than 3 of them, ranking and tau are undefined.
        n_sat = (t_rank >= _native_from_sigmoid(np.array(_SAT)) - 1e-6).sum(axis=1)
        ranked = n_sat <= 3
        df["EXPR_ref_tau"] = np.where((n_ok > 1) & (x_max[:, 0] > 0) & ranked, tau, np.nan)
    # Replicate-consistent per-tissue calls: every tested replicate of a tissue
    # (expressed; >= 2 per tissue) moves the same way by >= 0.5 log2. A saturated
    # allele is held at the ceiling: REF saturated with ALT below it is a loss of
    # at least the computed size (and the reverse for gains). Both alleles
    # saturated = change unknown, and the tissue is reported as not testable.
    r_c = np.where(np.isfinite(ref), _native_from_sigmoid(ref), np.nan)
    a_c = np.where(np.isfinite(alt), _native_from_sigmoid(alt), np.nan)
    both_sat = (ref >= _SAT) & (alt >= _SAT)
    with np.errstate(all="ignore"):
        rep = np.log2((a_c + _EXPR_PSEUDOCOUNT) / (r_c + _EXPR_PSEUDOCOUNT))
    rep = np.where((r_c >= _EXPR_MIN_REF) & ~both_sat, rep, np.nan)
    n_tested = np.zeros(len(df), int)
    down = np.zeros((len(df), len(tissues)), bool)
    up = np.zeros_like(down)
    sat_t = np.zeros_like(down)
    for j, t in enumerate(tissues):
        cols = tissue_of == t
        x = rep[:, cols]
        ok = np.isfinite(x)
        tested = ok.sum(axis=1) >= 2
        n_tested += tested
        down[:, j] = tested & np.where(ok, x <= -_EXPR_LOSS_LFC, True).all(axis=1)
        up[:, j] = tested & np.where(ok, x >= _EXPR_LOSS_LFC, True).all(axis=1)
        sat_t[:, j] = ~tested & both_sat[:, cols].any(axis=1)
    df["EXPR_n_tissues_tested"] = n_tested
    df["EXPR_n_tissues_down"] = down.sum(axis=1)
    df["EXPR_n_tissues_up"] = up.sum(axis=1)
    df["EXPR_down_tissues"] = [",".join(tissues[r]) for r in down]
    df["EXPR_up_tissues"] = [",".join(tissues[r]) for r in up]
    df["EXPR_saturated_tissues"] = [",".join(tissues[r]) for r in sat_t]
    order = np.argsort(-np.nan_to_num(t_rank, nan=-np.inf), axis=1)[:, :3]
    df["EXPR_top_tissues"] = [
        ",".join(tissues[j] for j in row if np.isfinite(t_rank[i, j])) if ranked[i] else f"saturated:{n_sat[i]}"
        for i, row in enumerate(order)
    ]
    return df


def rna_tags(df):
    """
    NT_Tags: replicate-consistent GTEx RNA-coverage tags (annotations, never the primary call).

      RNA_LOSS_BROAD                     loss in >= half of >= 5 tested tissues
      RNA_LOSS_TISSUE_SPECIFIC[t1,...]   loss in 1 to max(2, 20%) of >= 5 tested tissues
      RNA_LOSS_MULTI_TISSUE[t1,...]      loss in more tissues than that but fewer than half
      RNA_GAIN_TISSUE_SPECIFIC[t1,...]   the same for gains (broad gain carried no signal)

    A tissue counts only when all its tested replicates agree (|log2FC| >= 0.5).
    Expressed tissues whose change cannot be measured (both alleles saturated:
    usually the gene's most expressed tissues) are named in the tag, e.g.
    RNA_LOSS_TISSUE_SPECIFIC[kidney; not testable: liver].
    This is predicted RNA coverage AT THE VARIANT POSITION (mostly exon
    inclusion), not gene expression. The tissues named are where the change is
    predicted; they often differ from the gene's main tissue (EXPR_top_tissues).
    The 30 GTEx tissues lack heart and retina.
    """
    if "EXPR_n_tissues_tested" not in df.columns:
        return pd.Series("", index=df.index)
    nt = df["EXPR_n_tissues_tested"].fillna(0).to_numpy()
    dn = df["EXPR_n_tissues_down"].fillna(0).to_numpy()
    upn = df["EXPR_n_tissues_up"].fillna(0).to_numpy()
    enough, small = nt >= 5, np.maximum(2, 0.2 * nt)
    tags = [[] for _ in range(len(df))]
    for i in np.where(enough & (dn >= 0.5 * nt))[0]:
        tags[i].append("RNA_LOSS_BROAD")
    for i in np.where(enough & (dn >= 1) & (dn <= small))[0]:
        tags[i].append(f"RNA_LOSS_TISSUE_SPECIFIC[{df['EXPR_down_tissues'].iat[i]}]")
    for i in np.where(enough & (dn > small) & (dn < 0.5 * nt))[0]:
        tags[i].append(f"RNA_LOSS_MULTI_TISSUE[{df['EXPR_down_tissues'].iat[i]}]")
    for i in np.where(enough & (upn >= 1) & (upn <= small))[0]:
        tags[i].append(f"RNA_GAIN_TISSUE_SPECIFIC[{df['EXPR_up_tissues'].iat[i]}]")
    sat = df["EXPR_saturated_tissues"].fillna("").astype(str).to_numpy() \
        if "EXPR_saturated_tissues" in df.columns else np.full(len(df), "")
    for i, row in enumerate(tags):
        if row and sat[i]:
            note = f"not testable: {sat[i]}"
            tags[i] = [t[:-1] + f"; {note}]" if t.endswith("]") else f"{t}[{note}]" for t in row]
    return pd.Series(["; ".join(t) for t in tags], index=df.index)


_REG_ELEMENTS = ("enhancer_Tissue_specific", "promoter_Tissue_specific", "enhancer_Tissue_invariant",
                 "promoter_Tissue_invariant", "CTCF-bound")


def regulatory_sign(df):
    """
    REG_dominant_sign: sign of the promoter/enhancer/CTCF-bound change that is
    largest relative to its noise floor. Raw |delta| would compare elements on
    different scales (the tissue-specific enhancer floor is 0.11, the others 0.08).
    """
    els = [e for e in _REG_ELEMENTS if f"D_BED_{e}" in df.columns]
    if not els:
        return pd.Series(0.0, index=df.index)
    v = df[[f"D_BED_{e}" for e in els]].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(float)
    floor = np.array([_NOISE_FLOOR[e] for e in els])
    j = (np.abs(v) / floor).argmax(axis=1)
    return pd.Series(np.sign(v[np.arange(len(v)), j]), index=df.index)


def splice_max_abs_delta(df):
    """SPLICE_max_abs_delta: the larger of |delta splice donor| and |delta splice acceptor|."""
    cols = [c for c in ("D_BED_splice_donor", "D_BED_splice_acceptor") if c in df.columns]
    if not cols:
        return pd.Series(0.0, index=df.index)
    return df[cols].apply(pd.to_numeric, errors="coerce").abs().max(axis=1)


def splice_min_delta(df):
    """SPLICE_min_delta: the more negative of delta splice donor and delta splice acceptor."""
    cols = [c for c in ("D_BED_splice_donor", "D_BED_splice_acceptor") if c in df.columns]
    if not cols:
        return pd.Series(0.0, index=df.index)
    return df[cols].apply(pd.to_numeric, errors="coerce").min(axis=1)


# Derived from D_BED columns alone, so the engine computes them when a rule needs them.
_ON_DEMAND_FEATURES = {"REG_dominant_sign": regulatory_sign, "SPLICE_max_abs_delta": splice_max_abs_delta,
                       "SPLICE_min_delta": splice_min_delta}


def compute_dnase_lfc(df, track_metadata):
    """
    LFC_max_abs_DNase as inference.py writes it on new runs: per DNase-seq track,
    log2(raw_alt + 1) - log2(raw_ref + 1) with raw = the softplus head output; the
    signed value with the largest magnitude. Stored values are sigmoid(raw), so
    raw = logit(stored); tracks stored as exactly 1.0 cannot be recovered and are
    skipped (as in lfc_from_deltas.py).
    """
    meta = track_metadata if isinstance(track_metadata, pd.DataFrame) else pd.read_csv(track_metadata)
    ids = [i for i in meta.loc[meta["assay"].astype(str).str.contains("DNase"), "file_id"].astype(str)
           if f"D_BW_{i}" in df.columns and f"REF_BW_{i}" in df.columns]
    if not ids:
        df["LFC_max_abs_DNase"] = np.nan
        return df
    ref = df[[f"REF_BW_{i}" for i in ids]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    alt = ref + df[[f"D_BW_{i}" for i in ids]].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    with np.errstate(all="ignore"):
        raw = lambda p: np.where((p > 0) & (p < 1), np.log(p) - np.log1p(-p), np.nan)  # noqa: E731
        lfc = np.log2(raw(alt) + 1.0) - np.log2(raw(ref) + 1.0)
    mag = np.where(np.isnan(lfc), -1.0, np.abs(lfc))
    i = mag.argmax(axis=1)
    df["LFC_max_abs_DNase"] = np.where(mag.max(axis=1) >= 0, lfc[np.arange(len(lfc)), i], np.nan)
    return df


def coding_context(df):
    """NT_Context: whether the model predicts the REF position inside an ORF."""
    if "REF_BED_ORF" not in df.columns:
        return pd.Series("", index=df.index)
    orf = pd.to_numeric(df["REF_BED_ORF"], errors="coerce")
    out = pd.Series("", index=df.index)
    out[orf >= 0.5] = "in_predicted_ORF"
    out[orf < 0.5] = "outside_predicted_ORF"
    return out


def add_derived_features(df, variant_type, track_metadata=None, ptc_table=None):
    """
    Add derived features for rule set v2 (no-ops when inputs are absent).

    FS_frameshift / FS_inframe   from allele lengths (indels)
    NMD_* / PTC_in_table         from the frameshift PTC table (optional)
    EXPR_*                       GTEx RNA-seq annotation (optional; feeds NT_Tags, not rules)
    LFC_max_abs_DNase            DNase accessibility change (optional; ACCESSIBILITY_* rules)
    REG_dominant_sign            direction of the largest regulatory-element change
    SPLICE_max_abs_delta         any splice-site change (SPLICE_INDUCED_EXONIZATION)
    SPLICE_min_delta             the larger splice-site loss (SPLICE_INDUCED_INTRONIZATION)
    """
    vt = variant_type.strip().lower()
    for feature, fn in _ON_DEMAND_FEATURES.items():
        df[feature] = fn(df)
    if vt == "indel":
        if {"ref", "alt"}.issubset(df.columns):
            size = df["alt"].astype(str).str.len() - df["ref"].astype(str).str.len()
        else:
            size = pd.to_numeric(df["indel_size"], errors="coerce").fillna(0).astype(int)
        df["FS_frameshift"] = ((size != 0) & (size.abs() % 3 != 0)).astype(int)
        df["FS_inframe"] = ((size != 0) & (size.abs() % 3 == 0)).astype(int)
        df["PTC_in_table"] = 0  # per row below, when a PTC table is supplied

    if vt == "indel" and ptc_table is not None:
        ptc = ptc_table if isinstance(ptc_table, pd.DataFrame) else pd.read_csv(ptc_table)
        nmd = pd.Series(ptc["nmd_predicted"].map(_to_bool).to_numpy(), index=_variant_key(ptc))
        nmd = nmd[~nmd.index.duplicated()]
        vals = nmd.reindex(_variant_key(df)).to_numpy(dtype=object)  # numpy bools fail "is True"
        df["NMD_predicted"] = np.array([v is True for v in vals], dtype=int)
        df["NMD_escape"] = np.array([v is False for v in vals], dtype=int)
        df["PTC_in_table"] = ((df["NMD_predicted"] + df["NMD_escape"]) > 0).astype(int)
        n_fs = int(df.get("FS_frameshift", pd.Series(0, index=df.index)).sum())
        n_hit = int(df["NMD_predicted"].sum() + df["NMD_escape"].sum())
        print(f"PTC table: {n_hit} of {n_fs} frameshift-length indels matched")
        if n_fs and n_hit == 0:
            warnings.warn("PTC table matched no variants: check chrom/pos/allele normalisation")

    if track_metadata is not None and any(c.startswith("D_BW_") for c in df.columns):
        df = compute_expression_features(df, track_metadata)
        if "LFC_max_abs_DNase" not in df.columns:
            df = compute_dnase_lfc(df, track_metadata)
    return df


# =============================================================================
# 1g. RULE TABLE — the rule layer as rows (scripts/export_rule_table.py)
# =============================================================================

_OPS = {"negative": "<=", "positive": ">=", "any": "|x|>="}


def _cond_label(cond):
    """Condition as text, e.g. 'splice_donor<=-0.20', '|exon|>=0.08', plus any presence guard."""
    name = cond['feature'].replace('D_BED_', '')
    if cond['direction'] == 'any':
        text = f"|{name}|>={abs(cond['threshold']):.2f}"
    else:
        text = f"{name}{_OPS[cond['direction']]}{cond['threshold']:.2f}"
    if 'ref_min' in cond:
        ref = (cond.get('ref_feature') or _ref_feature(cond['feature'])).replace('REF_BED_', 'REF_')
        text += f" [{ref}>={cond['ref_min']:.2f}]"
    return text


def _implies(a, b):
    """True if condition a passing means condition b passes (same feature and direction only)."""
    if a['feature'] != b['feature'] or a['direction'] != b['direction']:
        return False
    if 'ref_min' in b:  # b's presence guard must be implied by a's
        if 'ref_min' not in a or a.get('ref_feature') != b.get('ref_feature') or a['ref_min'] < b['ref_min']:
            return False
    return bool(_check_condition_vec(pd.Series([a['threshold']]), b['threshold'], b['direction']).iat[0])


def _always_fires(conds, rules):
    """True if every row passing all of conds also fires rules."""
    hit = lambda c: any(_implies(a, c) for a in conds)
    return any(hit(p) for p in rules['primary']) and all(hit(s) for s in rules.get('secondary', []))


def rule_table(variant_type="snp", ruleset=None):
    """
    The rule layer as a table: one row per condition, rules in the order
    assign_mechanisms_vectorized checks them.

    order_within_tier: 0-based position among rules of the same tier. The
    assignment sorts by tier with a stable sort, so ties keep the order the
    rules are written in (shared rules, then the variant-type rules).
    can_be_assigned: False when a higher-priority rule always fires whenever
    this rule fires, so this rule can never be the assigned mechanism;
    pre_empted_by names the rule(s) that win instead.
    ref_min: presence guard (the matching REF_ value must be at least this).
    source: "model" (NTv3 outputs) or "annotation" (allele lengths, transcripts).
    Limit: the check only compares conditions on the same feature and
    direction, so it misses blocking through other features.
    """
    ruleset = ruleset or RULESET_DEFAULT
    ordered = sorted(get_hypothesis_logic(variant_type, ruleset).items(), key=lambda x: x[1]['priority'])
    rows = []
    for i, (name, rules) in enumerate(ordered):
        higher = ordered[:i]
        secondary = rules.get('secondary', [])
        blocked = all(any(_always_fires([p] + secondary, h) for _, h in higher) for p in rules['primary'])
        blockers = [hn for hn, h in higher if any(_always_fires([p] + secondary, h) for p in rules['primary'])]
        order = sum(h['priority'] == rules['priority'] for _, h in higher)
        for role, conds in (("primary (OR)", rules['primary']), ("secondary (AND)", secondary)):
            for c in conds:
                rows.append({
                    "variant_type": variant_type,
                    "mechanism": name,
                    "tier": rules['priority'],
                    "order_within_tier": order,
                    "condition_role": role,
                    "feature": c['feature'],
                    "direction": c['direction'],
                    "operator": _OPS[c['direction']],
                    "threshold": c['threshold'],
                    "ref_min": c.get('ref_min', np.nan),
                    "description": rules.get('description', ''),
                    "source": rules.get('source', 'model'),
                    "ruleset": ruleset,
                    "can_be_assigned": not blocked,
                    "pre_empted_by": ", ".join(blockers) if blocked else "",
                })
    return pd.DataFrame(rows)


# =============================================================================
# 2. CORE FUNCTIONS — VECTORIZED (no df.apply, no row-by-row iteration)
# =============================================================================

def _check_condition_vec(series, threshold, direction):
    """Vectorized condition check. Returns boolean Series."""
    s = series.fillna(0)
    if direction == "negative":
        return s <= threshold
    elif direction == "positive":
        return s >= threshold
    elif direction == "any":
        return s.abs() >= abs(threshold)
    return pd.Series(False, index=series.index)


def _get_column_safe(df, feature):
    """Get a column from df, returning zeros if missing."""
    if feature in df.columns:
        return df[feature].fillna(0)
    return pd.Series(0, index=df.index, dtype=float)


def _ref_feature(feature):
    """D_BED_x -> REF_BED_x (the REF-allele value used by presence guards)."""
    return "REF_" + feature[2:] if feature.startswith("D_") else None


def _condition_mask(df, cond):
    """Threshold test plus the optional presence guard (ref_min on REF_<element>)."""
    col = _get_column_safe(df, cond["feature"])
    mask = _check_condition_vec(col, cond["threshold"], cond["direction"])
    if cond.get("missing") == "fail":  # a missing input fails instead of reading as 0
        present = df[cond["feature"]].notna() if cond["feature"] in df.columns else False
        mask = mask & present
    if "ref_min" in cond:
        ref = _get_column_safe(df, cond.get("ref_feature") or _ref_feature(cond["feature"]))
        mask = mask & (ref >= cond["ref_min"])
    return mask, col


def _rule_text(df, rules, rows):
    """Assigned rule per row: primary conditions that fired (OR), then secondary conditions (AND), with observed values."""
    def part(cond):
        mask, col = _condition_mask(df, cond)
        text = _cond_label(cond) + ' [obs ' + col[rows].map('{:.3f}'.format) + ']'
        return text, mask[rows]

    out = pd.Series('', index=df.index[rows])
    for cond in rules['primary']:
        text, hit = part(cond)
        out = out.where(~hit, out.where(out == '', out + ' OR ') + text)
    if rules.get('secondary'):
        out = out.where(~out.str.contains(' OR '), '(' + out + ')')
        for cond in rules['secondary']:
            out = out + ' AND ' + part(cond)[0]
    return out


def missing_rule_features(df, hypothesis_logic):
    """Rule features absent from df, excluding optional inputs (missing = treated as 0)."""
    needed = set()
    for rules in hypothesis_logic.values():
        for cond in rules["primary"] + rules.get("secondary", []):
            needed.add(cond["feature"])
            if "ref_min" in cond:
                needed.add(cond.get("ref_feature") or _ref_feature(cond["feature"]))
    return sorted(f for f in needed if f not in df.columns and not f.startswith(_OPTIONAL_FEATURES))


def assign_mechanisms_vectorized(df, hypothesis_logic):
    """
    Vectorized mechanism assignment across the entire dataframe.

    For each mechanism, evaluates primary (OR) and secondary (AND) conditions
    using numpy/pandas vectorized ops. No row-by-row iteration.

    Adds columns: NT_Mechanism, NT_Description, NT_Trigger,
                  NT_All_Mechanisms, NT_Mechanism_Count,
                  NT_Tier (-1 if no rule fired), NT_Rule (assigned rule with
                  observed values), NT_Scored (False when every rule input is
                  NaN; such rows fall to UNCERTAIN_SIGNIFICANCE), and
                  NT_Model_Mechanism (first match among rules whose source is
                  the model, i.e. ignoring annotation-derived rules)
    """
    needed = {c.get("feature") for r in hypothesis_logic.values()
              for c in r.get("primary", []) + r.get("secondary", [])}
    for feature, fn in _ON_DEMAND_FEATURES.items():  # derivable from D_BED: never silently absent
        if feature in needed and feature not in df.columns:
            df[feature] = fn(df)
    missing = missing_rule_features(df, hypothesis_logic)
    if missing:
        warnings.warn(f"Rule features missing from input (treated as 0): {missing}")
    sorted_hypotheses = sorted(hypothesis_logic.items(), key=lambda x: x[1]['priority'])

    # Pre-compute: for each mechanism, a boolean mask of matching rows
    # and the trigger info (feature name + value for the first matching primary)
    mech_names = []
    mech_masks = []
    mech_priorities = []
    mech_descriptions = []
    mech_sources = []
    mech_trigger_features = []  # Series of trigger feature name per row
    mech_trigger_values = []    # Series of trigger value per row

    for mech_name, rules in sorted_hypotheses:
        # PRIMARY (OR): build mask for each primary condition, then OR them
        primary_masks = []
        primary_features = []
        for cond in rules['primary']:
            mask, col = _condition_mask(df, cond)
            primary_masks.append(mask)
            primary_features.append((cond['feature'], col))

        if not primary_masks:
            continue

        primary_or = primary_masks[0]
        for m in primary_masks[1:]:
            primary_or = primary_or | m

        # SECONDARY (AND): all must pass
        secondary_and = pd.Series(True, index=df.index)
        for cond in rules.get('secondary', []):
            mask, _ = _condition_mask(df, cond)
            secondary_and = secondary_and & mask

        combined = primary_or & secondary_and

        if combined.sum() == 0:
            continue

        # Determine which primary condition triggered (first match)
        trigger_feat = pd.Series("", index=df.index)
        trigger_val = pd.Series(0.0, index=df.index)
        assigned = pd.Series(False, index=df.index)

        for mask_i, (feat_name, feat_col) in zip(primary_masks, primary_features):
            new_assign = mask_i & combined & ~assigned
            trigger_feat = trigger_feat.where(~new_assign, feat_name.replace('D_BED_', ''))
            trigger_val = trigger_val.where(~new_assign, feat_col)
            assigned = assigned | new_assign

        mech_names.append(mech_name)
        mech_masks.append(combined)
        mech_priorities.append(rules['priority'])
        mech_descriptions.append(rules.get('description', ''))
        mech_sources.append(rules.get('source', 'model'))
        mech_trigger_features.append(trigger_feat)
        mech_trigger_values.append(trigger_val)

    # Primary mechanism = first match (sorted by priority already)
    nt_mechanism = pd.Series('UNCERTAIN_SIGNIFICANCE', index=df.index)
    nt_model_mechanism = pd.Series('UNCERTAIN_SIGNIFICANCE', index=df.index)
    nt_description = pd.Series('No NT signal above noise floor', index=df.index)
    nt_trigger = pd.Series('', index=df.index)
    nt_all_mechs = pd.Series('', index=df.index)
    nt_mech_count = pd.Series(0, index=df.index, dtype=int)
    nt_tier = pd.Series(-1, index=df.index, dtype=int)
    nt_rule = pd.Series('', index=df.index)

    has_primary = pd.Series(False, index=df.index)
    has_model = pd.Series(False, index=df.index)

    # Iterate mechanisms (not rows) — O(mechanisms)
    for mname, mask, prio, desc, src, tfeat, tval in zip(
        mech_names, mech_masks, mech_priorities, mech_descriptions, mech_sources,
        mech_trigger_features, mech_trigger_values
    ):
        nt_mech_count = nt_mech_count + mask.astype(int)

        mech_tag = f"{mname}(P{prio})"
        current_all = nt_all_mechs[mask]
        nt_all_mechs[mask] = current_all.where(
            current_all == '', current_all + '; '
        ) + mech_tag

        new_primary = mask & ~has_primary
        if new_primary.sum() > 0:
            nt_mechanism[new_primary] = mname
            nt_description[new_primary] = desc
            nt_trigger[new_primary] = tfeat[new_primary] + '=' + tval[new_primary].map(lambda v: f"{v:.3f}")
            nt_tier[new_primary] = prio
            nt_rule[new_primary] = _rule_text(df, hypothesis_logic[mname], new_primary)
            has_primary = has_primary | new_primary
        if src == 'model':
            new_model = mask & ~has_model
            nt_model_mechanism[new_model] = mname
            has_model = has_model | new_model

    df['NT_Mechanism'] = nt_mechanism
    df['NT_Description'] = nt_description
    df['NT_Trigger'] = nt_trigger
    df['NT_All_Mechanisms'] = nt_all_mechs
    df['NT_Mechanism_Count'] = nt_mech_count
    df['NT_Tier'] = nt_tier
    df['NT_Rule'] = nt_rule
    inputs = sorted({c['feature'] for r in hypothesis_logic.values()
                     for c in r['primary'] + r.get('secondary', [])} & set(df.columns))
    df['NT_Scored'] = df[inputs].notna().any(axis=1)
    df['NT_Model_Mechanism'] = nt_model_mechanism

    return df


def extract_top_signals_vectorized(df, delta_cols, k=3):
    """
    Vectorized extraction of top K signals by magnitude, gain, and loss.
    
    Uses numpy argsort on the delta matrix instead of row-by-row iteration.
    """
    mat = df[delta_cols].fillna(0).values  # (n_variants, n_features)
    col_names = np.array([c.replace('D_BED_', '') for c in delta_cols])
    n = mat.shape[0]
    
    def _format_topk(indices, values):
        """Format top-k as string column."""
        results = []
        for i in range(n):
            parts = []
            for j in range(min(k, len(indices[i]))):
                idx = indices[i][j]
                val = values[i][idx] if isinstance(idx, (int, np.integer)) else values[i][j]
                parts.append(f"{col_names[indices[i][j]]}={mat[i, indices[i][j]]:.3f}")
            results.append("; ".join(parts) if parts else "None")
        return results
    
    # Top by absolute magnitude
    abs_mat = np.abs(mat)
    abs_topk = np.argsort(-abs_mat, axis=1)[:, :k]
    
    abs_strs = []
    for i in range(n):
        parts = [f"{col_names[j]}={mat[i, j]:.3f}" for j in abs_topk[i]]
        abs_strs.append("; ".join(parts))
    
    # Top gains (positive values, descending)
    gain_strs = []
    for i in range(n):
        pos_idx = np.where(mat[i] > 0.01)[0]
        if len(pos_idx) == 0:
            gain_strs.append("None")
        else:
            sorted_pos = pos_idx[np.argsort(-mat[i, pos_idx])][:k]
            gain_strs.append("; ".join(f"{col_names[j]}={mat[i,j]:.3f}" for j in sorted_pos))
    
    # Top losses (negative values, ascending)
    loss_strs = []
    for i in range(n):
        neg_idx = np.where(mat[i] < -0.01)[0]
        if len(neg_idx) == 0:
            loss_strs.append("None")
        else:
            sorted_neg = neg_idx[np.argsort(mat[i, neg_idx])][:k]
            loss_strs.append("; ".join(f"{col_names[j]}={mat[i,j]:.3f}" for j in sorted_neg))
    
    df['Top_Abs_Signals'] = abs_strs
    df['Top_Gain_Signals'] = gain_strs
    df['Top_Loss_Signals'] = loss_strs
    
    return df




# =============================================================================
# 3. MAIN EXECUTION
# =============================================================================

def run_assignment(input_file, output_file, variant_type, *, ruleset=RULESET_DEFAULT,
                   track_metadata="auto", ptc_table="auto"):
    """
    Run mechanism assignment pipeline for a given variant type.

    Parameters
    ----------
    input_file : str
        Path to input parquet.
    output_file : str
        Path to output CSV.
    variant_type : str
        "snp" or "indel".
    ruleset : str
        "v2" (default) or "v1" (rules as published in the MAGI paper).
    track_metadata : path, DataFrame, "auto" or None
        BigWig track metadata for the EXPR_* annotation (v2). "auto" searches
        the repository for functional_tracks_metadata_human.csv.
    ptc_table : path, DataFrame, "auto" or None
        Frameshift PTC table from ptc_distance_vs_signal.py (v2, indels), for
        FRAMESHIFT_NMD / FRAMESHIFT_NMD_ESCAPE. "auto" uses it when present.

    v2 adds the columns NT_Model_Mechanism (model-derived rules only),
    NT_Context (in/outside the predicted ORF) and NT_Tags (RNA-coverage tags).
    """
    vt = variant_type.strip().lower()
    logic = get_hypothesis_logic(vt, ruleset)
    if isinstance(track_metadata, str) and track_metadata == "auto":
        track_metadata = default_track_metadata() if ruleset != "v1" else None
    if isinstance(ptc_table, str) and ptc_table == "auto":
        ptc_table = default_ptc_table() if (ruleset != "v1" and vt == "indel") else None

    print(f"{'='*60}")
    print(f"  MECHANISM ASSIGNMENT — {vt.upper()} — ruleset {ruleset}")
    print(f"{'='*60}")

    print(f"Loading {input_file}...")
    df = pd.read_parquet(input_file)
    print(f"Loaded {len(df)} variants")

    delta_cols = [c for c in df.columns if c.startswith("D_BED_")]
    print(f"Found {len(delta_cols)} delta columns")

    df[delta_cols] = df[delta_cols].apply(pd.to_numeric, errors='coerce')

    if ruleset != "v1":
        print(f"Derived features (track metadata: {track_metadata}; PTC table: {ptc_table})...")
        df = add_derived_features(df, vt, track_metadata=track_metadata, ptc_table=ptc_table)

    # --- ASSIGN MECHANISMS (vectorized) ---
    print("\nAssigning NT mechanisms...")
    df = assign_mechanisms_vectorized(df, logic)
    df['NT_Ruleset'] = ruleset
    if ruleset != "v1":
        df['NT_Context'] = coding_context(df)
        df['NT_Tags'] = rna_tags(df)

    # --- EXTRACT TOP SIGNALS (vectorized) ---
    print("Extracting top signals...")
    df = extract_top_signals_vectorized(df, delta_cols)

    # --- SUMMARY ---
    print(f"\n{'='*60}")
    print("MECHANISM ASSIGNMENT SUMMARY")
    print(f"{'='*60}")
    print(df['NT_Mechanism'].value_counts())

    print(f"\nPriority tier distribution:")
    tier_map = {name: rules['priority'] for name, rules in logic.items()}
    df['_tier'] = df['NT_Mechanism'].map(tier_map).fillna(-1).astype(int)
    print(df['_tier'].value_counts().sort_index())
    df.drop(columns=['_tier'], inplace=True)

    # Coverage
    n_assigned = (df['NT_Mechanism'] != 'UNCERTAIN_SIGNIFICANCE').sum()
    print(f"\nCoverage: {n_assigned}/{len(df)} ({100*n_assigned/len(df):.1f}%) variants assigned a mechanism")

    df.to_csv(output_file)
    print(f"Saved to: {output_file}")

    return df


def main():
    # --- SNPs ---
    df_snp = run_assignment(
        input_file="parquet/annotated_snps_signaled.parquet",
        output_file="snps_assigned_mechanisms.csv",
        variant_type="snp"
    )

    print("\n")

    # --- INDELs ---
    df_indel = run_assignment(
        input_file="parquet/annotated_indels_signaled.parquet",
        output_file="indels_assigned_mechanisms.csv",
        variant_type="indel"
    )

    return df_snp, df_indel


if __name__ == "__main__":
    df_snp, df_indel = main()
