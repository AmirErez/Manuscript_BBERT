#!/usr/bin/env python
"""Point 6: rank mito & chloroplast genes by % reads classified bacterial.

Gene symbols in the GenBank-derived manifest are inconsistent: records with a
/gene qualifier give clean symbols (cox1, nad1, atpB, rpl2) while records with
only /product give a squashed product string (nadhdehydrogenasesubunit1). Both
denote the same gene. We therefore re-derive a CANONICAL gene symbol and a
functional class from the reliable English /product text, then aggregate BBERT
reads per canonical gene (reads -> recid -> cds_id -> canonical gene)."""
import csv, glob, re, os
import pandas as pd, numpy as np
WD="/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert"
OUT=f"{WD}/bbert_out2"; DB="/sci/backup/ofinkel/moshea/kegg_cascade/kofam/db"
MINREADS=300
ROM={"i":"1","ii":"2","iii":"3","iv":"4","v":"5","vi":"6","vii":"7","viii":"8","ix":"9","x":"10","xi":"11"}

def canon(gene, product, cat):
    """Return canonical lowercase gene symbol from product (fallback: gene)."""
    g=str(gene).strip().lower()
    p=str(product).strip().lower()
    pn=re.sub(r'[^a-z0-9]+',' ',p).strip()
    # keep an already-clean short symbol
    if re.fullmatch(r'(nad|nd)\d+l?|cox[123]|cob|atp\d+|sdh\d+|rp[sl]\d+|rpo[abc][12]?|psa[a-z]|psb[a-z]|ndh[a-z]|pet[a-z]|ccs?a|ccm[a-z]+|cem[a-z]|chl[a-z]|rbcl|ycf\d+|clpp|accd|mat[rk]|inf[abc]|mtt[a-z]|tatc',g):
        return g
    # --- ribosomal proteins (both organelles) ---
    m=re.search(r'ribosomal protein (s|l)\s*(\d+)',pn)
    if m: return f"rp{m.group(1)}{m.group(2)}"
    # --- RNA polymerase (chloro) ---
    m=re.search(r'rna polymerase (alpha|beta|beta\b).*subunit|rna polymerase subunit (alpha|beta)',pn)
    if 'rna polymerase' in pn:
        if 'alpha' in pn: return 'rpoa'
        if "beta'' " in p or 'c2' in pn: return 'rpoc2'
        if "beta'" in p or 'c1' in pn: return 'rpoc1'
        if 'beta' in pn: return 'rpob'
    # --- NADH dehydrogenase ---
    if cat=='mito':
        m=re.search(r'nadh.*subunit\s*(\d+l?|4l)',pn)
        if m: return f"nad{m.group(1)}"
        m=re.search(r'cytochrome c? ?oxidase subunit\s*([iv]+)',pn)
        if m: return f"cox{ROM.get(m.group(1),m.group(1))}"
        if re.search(r'\bcytochrome b\b',pn) and 'b6' not in pn: return 'cob'
        m=re.search(r'atp(?:ase)?(?: synthase)?.*subunit\s*(\d+)',pn)
        if m: return f"atp{m.group(1)}"
        m=re.search(r'succinate dehydrogenase.*subunit\s*(\d+)',pn)
        if m: return f"sdh{m.group(1)}"
    if cat=='chloroplast':
        # photosystem II
        if 'photosystem ii' in pn:
            mp={'cp47':'psbb','cp43':'psbc','d1':'psba','d2':'psbd','47 kda':'psbb','44 kda':'psbc'}
            for k,v in mp.items():
                if k in pn: return v
            m=re.search(r'photosystem ii (?:protein |reaction center protein )?([a-z])\b',pn)
            if m: return f"psb{m.group(1)}"
        if 'photosystem i ' in pn or pn.endswith('photosystem i'):
            mp={'vii':'psac','viii':'psai','ix':'psaj','xi':'psal','p700':'psaa'}
            for k,v in mp.items():
                if k in pn: return v
            m=re.search(r'photosystem i (?:subunit |protein )?([a-z])\b',pn)
            if m: return f"psa{m.group(1)}"
        m=re.search(r'(?:nadh|nad\(p\)h).*oxidoreductase subunit\s*([0-9a-z]+)',pn)
        if m: return f"ndh{m.group(1)}"
        if 'cytochrome b6/f' in p or 'cytochrome b6 f' in pn or 'subunit iv' in pn and 'cytochrome' in pn: return 'petd'
        if re.search(r'\bcytochrome b6\b',pn): return 'petb'
        if 'ribulose' in pn and 'large' in pn: return 'rbcl'
        if 'maturase' in pn: return 'matk'
        m=re.search(r'atp synthase cf[01].*(alpha|beta|gamma|delta|epsilon|subunit [abci])',pn)
        if m:
            mp={'alpha':'atpa','beta':'atpb','gamma':'atpg','delta':'atpd','epsilon':'atpe',
                'subunit a':'atpa','subunit b':'atpf','subunit c':'atph','subunit i':'atpi'}
            return mp.get(m.group(1),'atp')
    return g  # fall back to whatever symbol we have

def fclass(cat, canon_g, product):
    g=canon_g; p=str(product).lower()
    if re.match(r'^rp[sl]\d',g) or re.match(r'^rpo',g) or 'ribosomal protein' in p or 'rna polymerase' in p \
       or 'elongation factor' in p or 'initiation factor' in p:
        return "informational"
    if cat=="mito" and (re.match(r'^(nad|cox|cob|atp|sdh)',g) or
        any(k in p for k in ['nadh dehydrogenase','cytochrome c oxidase','cytochrome oxidase','cytochrome b ','atp synthase','atpase','succinate dehydrogenase'])):
        return "bioenergetic"
    if cat=="chloroplast" and (re.match(r'^(psa|psb|ndh|pet|atp|rbc)',g) or
        any(k in p for k in ['photosystem','plastoquinone','cytochrome b6','atp synthase','ribulose'])):
        return "bioenergetic"
    return "other"

# --- Parks membership per cds ---
thr={}
for row in csv.DictReader(open(f"{DB}/ko_list"),delimiter="\t"):
    try: t=float(row["threshold"])
    except: t=None
    thr[row["knum"]]=(t,row["score_type"])
parks=set(open(f"{WD}/annot/parks_kos.txt").read().split())
cds_parks={}
for line in open(f"{WD}/annot2/organelle_vs_parks.tbl"):
    if line.startswith("#"): continue
    p=line.split()
    if len(p)<9: continue
    cds,ko=p[0],p[2]; full=float(p[5]); dom=float(p[8])
    if ko not in parks: continue
    t,st=thr.get(ko,(None,"full")); sc=full if st=="full" else dom
    if t is None or sc>=t: cds_parks[cds]=ko

# --- per-CDS GC (from fna) ---
def gcpct(s):
    s=s.upper(); n=sum(s.count(b) for b in "ACGT")
    return 100*(s.count('G')+s.count('C'))/n if n else np.nan
cds_gc={}
for cat in ["mito","chloroplast"]:
    cid=None; seq=[]
    for line in open(f"{WD}/refs2/{cat}_cds.fna"):
        if line.startswith(">"):
            if cid: cds_gc[cid]=gcpct("".join(seq))
            cid=line[1:].split()[0]; seq=[]
        else: seq.append(line.strip())
    if cid: cds_gc[cid]=gcpct("".join(seq))

# --- cds_id -> (category, canon gene, fclass, parks) ---
man=pd.concat([pd.read_csv(f"{WD}/refs2/{c}_cds_manifest.tsv",sep="\t",dtype=str) for c in ["mito","chloroplast"]])
cds_info={}
gene_parks={}
gene_orgs={}     # (cat,gene) -> set(organism)
gene_gc={}       # (cat,gene) -> list of CDS GC
for _,r in man.iterrows():
    cg=canon(r["gene"],r["product"],r["category"])
    fc=fclass(r["category"],cg,r["product"])
    cds_info[r["cds_id"]]=(r["category"],cg,fc)
    gene_orgs.setdefault((r["category"],cg),set()).add(r["organism"])
    if r["cds_id"] in cds_gc: gene_gc.setdefault((r["category"],cg),[]).append(cds_gc[r["cds_id"]])
    if r["cds_id"] in cds_parks:
        gene_parks.setdefault((r["category"],cg),set()).add(cds_parks[r["cds_id"]])

# --- reads -> recid -> cds_id ---
def recid(rid):
    rid=rid.split()[0]; rid=re.sub(r'/[12]$','',rid); return rid.rsplit('_',2)[0]
frames=[]
for pq in sorted(glob.glob(f"{OUT}/mito_*_scores_len.parquet"))+sorted(glob.glob(f"{OUT}/chloroplast_*_scores_len.parquet")):
    df=pd.read_parquet(pq,columns=["id","bact_prob"])
    df["cds_id"]=df["id"].map(recid); frames.append(df)
allr=pd.concat(frames,ignore_index=True)
info=allr["cds_id"].map(cds_info)
allr=allr[info.notna()].copy(); info=info[info.notna()]
allr["category"]=[t[0] for t in info]; allr["gene"]=[t[1] for t in info]; allr["fclass"]=[t[2] for t in info]

rows=[]
for (cat,gene,fc),sub in allr.groupby(["category","gene","fclass"]):
    ggc=gene_gc.get((cat,gene),[])
    rows.append({"category":cat,"gene":gene,"fclass":fc,"n_reads":len(sub),
                 "n_genomes":len(gene_orgs.get((cat,gene),[])),
                 "gc":float(np.mean(ggc)) if ggc else np.nan,
                 "pct_bact_0.5":100*(sub.bact_prob>=0.5).mean(),
                 "pct_bact_0.9":100*(sub.bact_prob>=0.9).mean(),
                 "mean_bact_prob":sub.bact_prob.mean(),
                 "in_parks":(cat,gene) in gene_parks,
                 "parks_KO":";".join(sorted(gene_parks.get((cat,gene),[])))})
g=pd.DataFrame(rows)
g=g[g.n_reads>=MINREADS].sort_values(["category","pct_bact_0.5"],ascending=[True,False])
g.to_csv(f"{WD}/mito_chloro_gene_ranking.tsv",sep="\t",index=False)

# --- per-genome mean GC (for compositional scatter) ---
man["gc"]=man.cds_id.map(cds_gc)
gg=man.groupby(["category","organism"])["gc"].mean().reset_index().rename(columns={"gc":"mean_gc"})
gg.to_csv(f"{WD}/organelle_genome_gc.tsv",sep="\t",index=False)

for cat in ["mito","chloroplast"]:
    s=g[g.category==cat]
    print(f"\n===== {cat}: {len(s)} canonical genes (>= {MINREADS} reads) =====")
    print("  TOP (predominantly bacterial):")
    for _,r in s.head(12).iterrows():
        print(f"   {r.gene:8s} {r['pct_bact_0.5']:5.1f}%  {r.fclass:13s} parks={'Y' if r.in_parks else '-'}  n={int(r.n_reads)}")
    print("  BOTTOM (predominantly non-bacterial):")
    for _,r in s.tail(12).iloc[::-1].iterrows():
        print(f"   {r.gene:8s} {r['pct_bact_0.5']:5.1f}%  {r.fclass:13s} parks={'Y' if r.in_parks else '-'}  n={int(r.n_reads)}")
    print(f"  mean %bact by class (read-weighted): ")
    for fc,ss in s.groupby('fclass'):
        wm=100*(allr[(allr.category==cat)&(allr.fclass==fc)].bact_prob>=0.5).mean()
        print(f"    {fc:14s} genes={len(ss):3d}  read-weighted %bact={wm:5.1f}  unweighted={ss['pct_bact_0.5'].mean():5.1f}")
