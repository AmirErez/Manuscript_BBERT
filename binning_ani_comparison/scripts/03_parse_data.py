#!/usr/bin/env python3
"""Consolidate pipeline data into analysis-ready CSVs."""
import os
import pandas as pd

OUT  = "/sci/backup/ofinkel/moshea/bbert_comparison/data"
NB   = "/sci/backup/ofinkel/moshea/Efrat_Metagenomes_Novogene/coassembly"
BB   = "/sci/backup/ofinkel/moshea/Efrat_Metagenomes_Novogene/carR_BBERT_assembly_v2"
os.makedirs(OUT, exist_ok=True)

# ── Binette quality ──────────────────────────────────────────────────────────
nb_q = pd.read_csv(f"{NB}/bin_refinement/carR/binette/final_bins_quality_reports.tsv", sep='\t')
bb_q = pd.read_csv(f"{BB}/bin_refinement/binette/final_bins_quality_reports.tsv", sep='\t')
nb_q['pipeline'] = 'Standard'
bb_q['pipeline'] = 'BBERT'
quality = pd.concat([nb_q, bb_q], ignore_index=True)
quality.to_csv(f"{OUT}/binette_quality.csv", index=False)
print(f"Quality: {len(nb_q)} standard + {len(bb_q)} BBERT bins → {OUT}/binette_quality.csv")

# ── GTDB-Tk taxonomy ─────────────────────────────────────────────────────────
KEEP = ['user_genome', 'classification', 'closest_genome_reference',
        'closest_genome_ani', 'closest_genome_af', 'classification_method']

def _short_taxon(classif):
    """Return genus+species if available, else genus, else family."""
    parts = {}
    for seg in str(classif).split(';'):
        if '__' in seg:
            rank, val = seg.split('__', 1)
            parts[rank.strip()] = val.strip()
    s = parts.get('s', '')
    g = parts.get('g', '')
    f = parts.get('f', '')
    if s:
        return s
    if g:
        return f"{g} sp."
    if f:
        return f"{f} (novel)"
    return "unclassified"

def load_gtdb(path, pipeline):
    df = pd.read_csv(path, sep='\t')
    df = df[[c for c in KEEP if c in df.columns]].copy()
    df['pipeline'] = pipeline
    df['taxon_label'] = df['classification'].apply(_short_taxon)
    return df

nb_t = load_gtdb(f"{NB}/bin_collection/carR/gtdbtk/classify/gtdbtk.bac120.summary.tsv", 'Standard')
bb_t = load_gtdb(f"{BB}/bin_collection/gtdbtk/classify/gtdbtk.bac120.summary.tsv", 'BBERT')
taxonomy = pd.concat([nb_t, bb_t], ignore_index=True)
taxonomy.to_csv(f"{OUT}/taxonomy.csv", index=False)
print(f"Taxonomy → {OUT}/taxonomy.csv")

# ── Taxonomy match table ──────────────────────────────────────────────────────
MATCHES = [
    ("Caulobacteraceae (novel)",   "binette_bin1", "binette_bin1"),
    ("Bradyrhizobium algeriense",  "binette_bin2", "binette_bin2"),
    ("Bradyrhizobium sp036924515", "binette_bin3", "binette_bin3"),
    ("Piscinibacter sp.",          "binette_bin4", "binette_bin4"),
    ("Cellvibrio sp000263355",     "binette_bin5", "binette_bin5"),
    ("Neorhizobium sp.",           "binette_bin6", "binette_bin6"),
    # Methylophilus: 2 non-BBERT bins → 1 BBERT bin; excluded from ANI
]
matches_df = pd.DataFrame(MATCHES, columns=['taxon', 'nobbrt_bin', 'bbert_bin'])
matches_df.to_csv(f"{OUT}/taxonomy_matches.csv", index=False)
print(f"Matches: {len(matches_df)} pairs → {OUT}/taxonomy_matches.csv")

# ── QUAST assembly stats ──────────────────────────────────────────────────────
NB_QUAST = "/sci/backup/ofinkel/moshea/bbert_comparison/quast/nobbrt/report.tsv"
BB_QUAST = "/sci/backup/ofinkel/moshea/bbert_comparison/quast/bbert/report.tsv"

METRICS_WANT = {
    '# contigs': 'n_contigs',
    '# contigs (>= 0 bp)': 'n_contigs',
    'N50': 'N50_bp',
    'Total length': 'total_length_bp',
    'Total length (>= 0 bp)': 'total_length_bp',
    'Largest contig': 'largest_contig_bp',
    'GC (%)': 'GC_pct',
}

def parse_quast_report(path, label):
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 2:
                metric = parts[0].strip()
                value  = parts[1].strip()
                if metric in METRICS_WANT:
                    rows.append({'pipeline': label,
                                 'metric': METRICS_WANT[metric],
                                 'value': value.replace(',', '')})
    seen = set()
    deduped = []
    for r in rows:
        key = (r['pipeline'], r['metric'])
        if key not in seen:
            seen.add(key)
            deduped.append(r)
    return deduped

if os.path.exists(NB_QUAST) and os.path.exists(BB_QUAST):
    rows = parse_quast_report(NB_QUAST, 'Standard') + parse_quast_report(BB_QUAST, 'BBERT')
    asm_df = pd.DataFrame(rows)
    asm_df.to_csv(f"{OUT}/assembly_stats.csv", index=False)
    print(f"Assembly stats → {OUT}/assembly_stats.csv")
    print(asm_df.to_string(index=False))
else:
    print("WARNING: QUAST output not ready yet. Rerun after Task 2 job completes.")

# ── FastANI results ───────────────────────────────────────────────────────────
ANI_PATH = "/sci/backup/ofinkel/moshea/bbert_comparison/fastani/ani_results.txt"
if os.path.exists(ANI_PATH):
    ani = pd.read_csv(ANI_PATH, sep='\t', header=None,
                      names=['query', 'ref', 'ANI', 'matched_frags', 'total_frags'])
    ani['nobbrt_bin'] = ani['query'].apply(lambda p: os.path.splitext(os.path.basename(p))[0])
    ani['bbert_bin']  = ani['ref'].apply(lambda p: os.path.splitext(os.path.basename(p))[0])
    matched_set = {(r.nobbrt_bin, r.bbert_bin) for _, r in matches_df.iterrows()}
    ani_matched = ani[ani.apply(lambda r: (r['nobbrt_bin'], r['bbert_bin']) in matched_set, axis=1)].copy()
    ani_matched = ani_matched.merge(matches_df, on=['nobbrt_bin', 'bbert_bin'])
    ani_matched.to_csv(f"{OUT}/ani_matched.csv", index=False)
    print(f"ANI matched pairs: {len(ani_matched)} → {OUT}/ani_matched.csv")
    print(ani_matched[['taxon', 'ANI', 'matched_frags', 'total_frags']].to_string(index=False))
else:
    print("WARNING: FastANI output not ready yet. Rerun after Task 3 job completes.")

print("\nDone.")
