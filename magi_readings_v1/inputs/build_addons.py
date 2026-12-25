#!/usr/bin/env python3
"""Free annotation add-ons for the MAGI reading-pass table.

Reads inputs/variants.parquet and writes inputs/variants_v2.parquet (same rows, same key),
inputs/genes.parquet and inputs/ADDONS_REPORT.md. variants.parquet is never written.

Run: /opt/hpc/ddofer/magi-rebuttal/.venv/bin/python -I build_addons.py
Heavy steps cache under inputs/cache_*.parquet and are reused on a rerun.
"""
import os
import re
import subprocess
import sys
import traceback
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True

R = Path("/opt/hpc/ddofer/magi-rebuttal")
OUT = Path("/storage/users/ddofer/magi_readings_v1/inputs")
PANEL = Path("/storage/users/ddofer/magi_hackathon/hackathon")
DELTAS = PANEL / "data/magi/deltas"
DBNSFP = Path("/storage/data/references_and_sources/dbnsfp/5.3.1a_tabix")
MANE_PQ = R / "gradio_app/data/MANE_processed.parquet"
MANE_SUMMARY = Path("/storage/data/references_and_sources/mane/2025-12-04/MANE.GRCh38.v1.5.summary.txt.gz")
GENCC = Path("/storage/data/references_and_sources/gencc/2026-12-06/gencc-submissions_newformat.tsv")
CLINGEN = Path("/storage/data/references_and_sources/clingen/dosage_archive_20250923/ClinGen_gene_curation_list_GRCh38.tsv")
CONSTRAINT = Path("/storage/data/references_and_sources/gnomad/4.1_constraint/gnomad.v4.1.constraint_metrics.tsv")
GENOME = Path("/storage/data/references_and_sources/genomes/GRCh38_noalt/GRCh38.fa")

BED = ["protein_coding_gene", "lncRNA", "exon", "intron", "splice_donor", "splice_acceptor",
       "CTCF-bound", "polyA_signal", "enhancer_Tissue_specific", "enhancer_Tissue_invariant",
       "promoter_Tissue_specific", "promoter_Tissue_invariant", "5UTR+", "5UTR-", "3UTR+", "3UTR-",
       "skipped_exon", "always_on_exon", "start_codon", "stop_codon", "ORF"]
D_COLS = ["D_BED_" + n for n in BED]
REF_COLS = ["REF_BED_" + n for n in BED]

report = []
section = []


def log(msg=""):
    print(msg, flush=True)
    section.append(str(msg))


def step(title, fn, *a, **kw):
    """Run one item, catch and report a failure, keep going."""
    global section
    section = []
    report.append("")
    report.append("## " + title)
    report.append("")
    print("=== " + title, flush=True)
    try:
        return fn(*a, **kw)
    except Exception:
        tb = traceback.format_exc().strip()[-1500:]
        log("NOT DONE - raised:")
        for line in tb.splitlines():
            log("    " + line)
        return None
    finally:
        report.extend(section)


df = pd.read_parquet(OUT / "variants.parquet")
orig = df.copy()
assert df["key"].is_unique
human = df["species"] == "human"
snv = df["variant_type"] == "SNV"
panel = df["value_source"] == "panel"


# ---------------------------------------------------------------- 1. REF_BED for panel rows
def ref_bed_fill():
    cache = OUT / "cache_ref_bed.parquet"
    if cache.exists():
        ref = pd.read_parquet(cache)
    else:
        cols = ["chrom", "pos", "ref", "alt"] + REF_COLS + D_COLS
        parts = [pd.read_parquet(f, columns=cols) for f in sorted(DELTAS.glob("deltas_*.parquet"))]
        ref = pd.concat(parts, ignore_index=True)
        ref["key"] = ("human:" + ref["chrom"].str.replace("^chr", "", regex=True) + ":"
                      + ref["pos"].astype(str) + ":" + ref["ref"] + ":" + ref["alt"])
        ref = ref.drop_duplicates("key").set_index("key")[REF_COLS + D_COLS]
        ref.to_parquet(cache)
    log("- delta shards: %d unique variant keys with REF values" % len(ref))
    need = df.index[panel]
    keys = df.loc[need, "key"]
    hit = keys.isin(ref.index).to_numpy()
    log("- panel rows matched in the shards: %d of %d (%.2f%%)" % (hit.sum(), len(need), 100 * hit.mean()))
    sub = ref.reindex(keys[hit])
    a = df.loc[need[hit], D_COLS].to_numpy(float)
    b = sub[D_COLS].to_numpy(float)
    same = np.isclose(a, b, rtol=1e-5, atol=1e-6, equal_nan=True)
    log("- join check: the shards' D_BED values match the table's on %.2f%% of matched rows (%d differing cells)"
        % (100 * same.all(axis=1).mean(), int((~same).sum())))
    for c in REF_COLS:
        df.loc[need[hit], c] = sub[c].to_numpy()
    log("- REF_BED filled on %.2f%% of panel rows (%d still empty)"
        % (100 * df.loc[panel, REF_COLS[2]].notna().mean(), int(df.loc[panel, REF_COLS[2]].isna().sum())))
    log("- REF_BED present on %.2f%% of all rows" % (100 * df[REF_COLS[2]].notna().mean()))
    return True


step("1. Reference values for panel rows", ref_bed_fill)


# ---------------------------------------------------------------- 1b. gene symbol repair
def gene_repair():
    hgvs_gene = df['hgvs'].fillna('').str.extract(r'\(([^()]+)\):', expand=False)
    g = df['gene']
    digits = g.notna() & g.str.fullmatch(r'\d+')
    n_dig = int(digits.sum())
    df.loc[digits, 'gene'] = hgvs_gene[digits].to_numpy()
    missing = human & df['gene'].isna() & hgvs_gene.ne('')
    n_miss = int(missing.sum())
    df.loc[missing, 'gene'] = hgvs_gene[missing].to_numpy()
    df['gene'] = df['gene'].replace({'': None, '.': None})
    log('- rows whose gene was a 0/1 flag (build_features.py read the wrong column): %d; %d took a symbol from the HGVS bracket, %d had none'
        % (n_dig, int(digits.sum() - df.loc[digits, 'gene'].isna().sum()), int(df.loc[digits, 'gene'].isna().sum())))
    log('- human rows with no gene but an HGVS bracket: %d filled' % n_miss)
    # one symbol per row for joins: the first of a multi-symbol string
    df['gene_primary'] = df['gene'].str.split(r'[;,|]', regex=True).str[0].replace({'': None, '.': None})
    log('- gene present on %.2f%% of rows; %d distinct gene_primary symbols'
        % (100 * df['gene'].notna().mean(), df['gene_primary'].nunique()))
    return True


step('1b. Gene symbols', gene_repair)


# ---------------------------------------------------------------- 2. dbNSFP
DBNSFP_FIELDS = ['#chr', 'pos(1-based)', 'ref', 'alt', 'aaref', 'aaalt', 'aapos', 'genename',
                 'Ensembl_transcriptid', 'HGVSc_VEP', 'HGVSp_VEP', 'VEP_canonical', 'MANE',
                 'REVEL_score', 'AlphaMissense_score', 'CADD_phred', 'phyloP100way_vertebrate',
                 'gnomAD4.1_joint_AF']
SHORT = ['chrom', 'pos', 'ref', 'alt', 'aaref', 'aaalt', 'aapos', 'dbnsfp_gene', 'enst', 'hgvsc',
         'hgvs_protein', 'canonical', 'mane', 'revel', 'alphamissense', 'cadd_phred',
         'phylop100', 'gnomad_af']


def _dbnsfp_chrom(ch, pos, idx_str):
    'Raw dbNSFP lines for one chromosome, read in merged blocks (gap 5 kb) to avoid one seek per variant.'
    pos = np.sort(np.unique(pos))
    brk = np.flatnonzero(np.diff(pos) > 5000)
    starts, ends = np.r_[pos[0], pos[brk + 1]], np.r_[pos[brk], pos[-1]]
    bed = Path(os.environ.get('TMPDIR', '/tmp')) / ('dbnsfp_regions_%s.bed' % ch)
    bed.write_text(''.join('%s\t%d\t%d\n' % (ch, a - 1, b) for a, b in zip(starts, ends)))
    cmd = ('tabix -R %s %s/dbNSFP5.3.1a_variant.chr%s.gz | cut -f%s' % (bed, DBNSFP, ch, idx_str))
    out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout
    bed.unlink(missing_ok=True)
    want = set(pos.tolist())
    rows = []
    for line in out.splitlines():
        f = line.split('\t')
        if int(f[1]) in want:
            rows.append(f)
    return rows


def _pick(values, mane, canon):
    'The MANE Select transcript entry of a ;-list, else the VEP canonical one, else the first real value.'
    vals = values.split(';')
    for src in (mane, canon):
        for i, v in enumerate(src):
            if v and i < len(vals) and vals[i] not in ('.', ''):
                return vals[i]
    for v in vals:
        if v not in ('.', ''):
            return v
    return None


def dbnsfp_pull():
    cache = OUT / 'cache_dbnsfp.parquet'
    if cache.exists():
        d = pd.read_parquet(cache)
    else:
        header = subprocess.run('zcat %s/dbNSFP5.3.1a_variant.chr21.gz | head -1' % DBNSFP,
                                shell=True, capture_output=True, text=True, check=True).stdout.rstrip('\n').split('\t')
        idx = sorted(header.index(f) + 1 for f in DBNSFP_FIELDS)
        names = [SHORT[DBNSFP_FIELDS.index(header[i - 1])] for i in idx]
        idx_str = ','.join(str(i) for i in idx)
        want = df[human & snv]
        jobs = [(ch, g['pos'].to_numpy()) for ch, g in want.groupby('chrom') if len(g)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            got = list(pool.map(lambda j: _dbnsfp_chrom(j[0], j[1], idx_str), jobs))
        rows = [r for part in got for r in part]
        d = pd.DataFrame(rows, columns=names)
        log('- dbNSFP rows read for the %d human SNVs: %d (one per transcript set)' % (len(want), len(d)))
        d['key'] = 'human:' + d['chrom'] + ':' + d['pos'] + ':' + d['ref'] + ':' + d['alt']
        d = d[d['key'].isin(set(want['key']))].drop_duplicates('key')
        mane = d['mane'].str.split(';').map(lambda L: [v.strip() == 'Select' for v in L])
        canon = d['canonical'].str.split(';').map(lambda L: [v.strip() == 'YES' for v in L])
        for c in ['dbnsfp_gene', 'hgvs_protein', 'hgvsc', 'aaref', 'aaalt', 'aapos', 'revel', 'alphamissense']:
            d[c] = [_pick(v, m, k) for v, m, k in zip(d[c], mane, canon)]
        d['transcript_pick'] = np.where(mane.map(any), 'MANE Select',
                                        np.where(canon.map(any), 'VEP canonical', 'first transcript'))
        for c in ['cadd_phred', 'phylop100', 'gnomad_af', 'revel', 'alphamissense']:
            d[c] = pd.to_numeric(d[c].replace('.', np.nan), errors='coerce')
        d = d[['key', 'dbnsfp_gene', 'hgvs_protein', 'hgvsc', 'aaref', 'aaalt', 'aapos', 'transcript_pick',
               'revel', 'alphamissense', 'cadd_phred', 'phylop100', 'gnomad_af']]
        d.to_parquet(cache, index=False)
    log('- dbNSFP matched %d variants' % len(d))
    d = d.set_index('key')
    # consequence from the amino-acid change on the chosen transcript
    aar, aaa = d['aaref'].fillna('.'), d['aaalt'].fillna('.')
    prot = d['hgvs_protein'].fillna('')
    csq = pd.Series('splice or other coding', index=d.index)
    csq[aar.ne('.') & aaa.ne('.') & aar.ne(aaa)] = 'missense'
    csq[aar.ne('.') & aar.eq(aaa)] = 'synonymous'
    csq[aaa.eq('X')] = 'nonsense'
    csq[aar.eq('X')] = 'stop lost'
    csq[prot.str.contains(r'p\.Met1\?', regex=True)] = 'start lost'
    d['dbnsfp_consequence'] = csq
    idxmap = df['key'].map(lambda k: k)
    for c in ['hgvs_protein', 'revel', 'alphamissense', 'cadd_phred', 'phylop100', 'gnomad_af', 'transcript_pick']:
        df[c] = df['key'].map(d[c])
    df['dbnsfp_consequence'] = df['key'].map(d['dbnsfp_consequence'])
    # fill the cohort SNVs (and any other human SNV) that have no gene or consequence
    gene_gap = human & snv & df['gene'].isna()
    df.loc[gene_gap, 'gene'] = df.loc[gene_gap, 'key'].map(d['dbnsfp_gene']).to_numpy()
    df['gene_primary'] = df['gene'].str.split(r'[;,|]', regex=True).str[0].replace({'': None, '.': None})
    csq_gap = human & snv & (df['consequence'].isna() | df['consequence'].eq('.'))
    df.loc[csq_gap, 'consequence'] = df.loc[csq_gap, 'key'].map(d['dbnsfp_consequence']).to_numpy()
    df['consequence_source'] = np.where(csq_gap.to_numpy(), 'dbNSFP 5.3.1a', 'original table')
    df.loc[df['consequence'].isna(), 'consequence_source'] = None
    log('- match rate per set (human SNVs):')
    log('')
    log('| set | human SNVs | dbNSFP match | AlphaMissense (missense only) | REVEL (missense only) | CADD | gnomAD AF |')
    log('|---|---|---|---|---|---|---|')
    for s, sub in df[human & snv].groupby('value_source'):
        mis = sub[sub['dbnsfp_consequence'].eq('missense')]
        log('| %s | %d | %.1f%% | %s | %s | %.1f%% | %.1f%% |' % (
            s, len(sub), 100 * sub['cadd_phred'].notna().mean(),
            ('%.1f%%' % (100 * mis['alphamissense'].notna().mean())) if len(mis) else 'no missense',
            ('%.1f%%' % (100 * mis['revel'].notna().mean())) if len(mis) else 'no missense',
            100 * sub['cadd_phred'].notna().mean(), 100 * sub['gnomad_af'].notna().mean()))
    log('')
    cohort_snv = (df['value_source'] == 'cohort') & snv & human
    log('- cohort SNVs: gene now on %.1f%%, consequence on %.1f%% (was %.1f%% / %.1f%%)' % (
        100 * df.loc[cohort_snv, 'gene'].notna().mean(), 100 * df.loc[cohort_snv, 'consequence'].notna().mean(),
        100 * orig.loc[cohort_snv, 'gene'].notna().mean(), 100 * orig.loc[cohort_snv, 'consequence'].notna().mean()))
    log('- transcript used for the per-transcript fields: ' + str(df['transcript_pick'].value_counts().to_dict()))
    log('- dbNSFP covers coding and splice-site SNVs only, so intronic and intergenic SNVs do not match.')
    return True


step('2. Gene, protein change and population scores from dbNSFP', dbnsfp_pull)

df.to_parquet(OUT / 'cache_stage2.parquet', index=False)
Path(OUT / 'ADDONS_REPORT.md').write_text('\n'.join(report) + '\n')
