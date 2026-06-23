#!/usr/bin/env python
import glob, os, re, sys
import pandas as pd, numpy as np
WD="/sci/backup/ofinkel/moshea/Revision_Figures/organelle_bbert"
OUT=f"{WD}/bbert_out2"; THRS=[0.5,0.9]
# recid -> (category, organism, gene)
meta={}
def load(man, genecol):
    if not os.path.exists(man): return 0
    df=pd.read_csv(man,sep="\t",dtype=str); n=0
    for _,r in df.iterrows():
        meta[r["cds_id"]]=(r["category"],r["organism"],r.get(genecol,"NA")); n+=1
    return n
for m,gc in [("refs2/mito_cds_manifest.tsv","gene"),
             ("refs2/chloroplast_cds_manifest.tsv","gene"),
             ("refs2/bacteria_ctrl_cds_manifest.tsv","gene"),
             ("refs2/euk_scg_cds_manifest.tsv","busco_id"),
             ("refs2/euk_negctrl_cds_manifest.tsv","gene")]:
    print(f"{m}: {load(f'{WD}/{m}',gc)} records")
def recid(rid):
    rid=rid.split()[0]; rid=re.sub(r'/[12]$','',rid); return rid.rsplit('_',2)[0]
frames=[]
for pq in sorted(glob.glob(f"{OUT}/*_scores_len.parquet")):
    df=pd.read_parquet(pq,columns=["id","bact_prob"])
    df["recid"]=df["id"].map(recid); frames.append(df)
allr=pd.concat(frames,ignore_index=True)
allr["category"]=allr["recid"].map(lambda x: meta.get(x,(None,None,None))[0])
allr["organism"]=allr["recid"].map(lambda x: meta.get(x,(None,None,None))[1])
allr["gene"]=allr["recid"].map(lambda x: meta.get(x,(None,None,None))[2])
un=allr["category"].isna().sum()
print(f"total reads={len(allr)}, unmapped={un} ({100*un/len(allr):.2f}%)")
allr=allr.dropna(subset=["category"])
def rate(df,by):
    g=df.groupby(by); out=g.agg(n_reads=("bact_prob","size")).reset_index()
    for t in THRS: out[f"pct_bact_{t}"]=g["bact_prob"].apply(lambda s:100*(s>=t).mean()).values
    out["mean_bact_prob"]=g["bact_prob"].mean().values
    return out
org=rate(allr,["category","organism"])         # per-genome -> error bars
org.to_csv(f"{WD}/bbert_rate_by_organism2.tsv",sep="\t",index=False)
gene=rate(allr,["category","gene"])
gene.to_csv(f"{WD}/bbert_rate_by_gene2.tsv",sep="\t",index=False)
# category summary from per-organism (mean over genomes) + read-pooled
rows=[]
for c,sub in org.groupby("category"):
    vals=sub["pct_bact_0.5"].values; v9=sub["pct_bact_0.9"].values
    pooled=allr[allr.category==c]
    rows.append({"category":c,"n_genomes":len(sub),
        "mean_pct_bact_0.5":vals.mean(), "sd_0.5":vals.std(ddof=1),
        "sem_0.5":vals.std(ddof=1)/np.sqrt(len(sub)),
        "ci95_0.5":1.96*vals.std(ddof=1)/np.sqrt(len(sub)),
        "mean_pct_bact_0.9":v9.mean(), "ci95_0.9":1.96*v9.std(ddof=1)/np.sqrt(len(sub)),
        "pooled_pct_0.5":100*(pooled.bact_prob>=0.5).mean()})
cat=pd.DataFrame(rows)
cat.to_csv(f"{WD}/bbert_rate_by_category2.tsv",sep="\t",index=False)
print("\n=== category (mean over genomes ± 95% CI) ===")
print(cat[["category","n_genomes","mean_pct_bact_0.5","ci95_0.5","mean_pct_bact_0.9","pooled_pct_0.5"]].to_string(index=False))
