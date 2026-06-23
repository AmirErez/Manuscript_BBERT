#!/usr/bin/env python
"""Revision figure: BBERT bacterial-classification of organelle & eukaryotic genes.
A: per-category rate (50 genomes/group, mean +/- 95% CI, 0.9 overlay, per-genome pts).
B/C: per-gene rate, mito & chloroplast (multi-genome named genes), by functional class,
     Parks-set membership flagged -> answers "which genes look bacterial".
D/E: per-gene %bact vs GC content (Spearman rho) -> the compositional reasoning."""
import os, re
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
HERE=os.path.dirname(os.path.abspath(__file__)); REV=os.path.dirname(HERE)
cat=pd.read_csv(f"{HERE}/bbert_rate_by_category2.tsv",sep="\t")
org=pd.read_csv(f"{HERE}/bbert_rate_by_organism2.tsv",sep="\t")
rk =pd.read_csv(f"{HERE}/mito_chloro_gene_ranking.tsv",sep="\t")

LAB={"bacteria_ctrl":"Bacteria\n(positive ctrl)","mito":"Mitochondria","chloroplast":"Chloroplast",
     "euk_scg":"Eukaryotic\nSCG","euk_negctrl":"Eukaryote\n(negative ctrl)"}
ORD=["bacteria_ctrl","mito","chloroplast","euk_scg","euk_negctrl"]
COL={"bacteria_ctrl":"#555555","mito":"#D55E00","chloroplast":"#009E73",
     "euk_scg":"#CC79A7","euk_negctrl":"#56B4E9"}
FCOL={"informational":"#0072B2","bioenergetic":"#D55E00","other":"#BBBBBB"}
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["DejaVu Sans","Arial"],
                    "font.size":9,"axes.labelsize":10})

fig=plt.figure(figsize=(7.6,10.4))
gs=fig.add_gridspec(3,2,height_ratios=[1.0,1.35,0.95],hspace=0.42,wspace=0.30)

# ---- Panel A : category bars ----
axA=fig.add_subplot(gs[0,:])
x=np.arange(len(ORD)); w=0.6
m05=[cat.loc[cat.category==c,"mean_pct_bact_0.5"].values[0] for c in ORD]
ci05=[cat.loc[cat.category==c,"ci95_0.5"].values[0] for c in ORD]
m09=[cat.loc[cat.category==c,"mean_pct_bact_0.9"].values[0] for c in ORD]
axA.bar(x,m05,w,color=[COL[c] for c in ORD],alpha=0.92,zorder=2,
        yerr=ci05,capsize=4,error_kw=dict(lw=1.1,ecolor="#222222",zorder=6),label="bact_prob ≥ 0.5")
axA.bar(x,m09,w*0.45,color="#222222",alpha=0.85,zorder=3,label="bact_prob ≥ 0.9")
rng=np.random.RandomState(0)
for i,c in enumerate(ORD):
    s=org[org.category==c]
    jit=(rng.rand(len(s))-0.5)*w*0.72
    axA.scatter(np.full(len(s),i)+jit,s["pct_bact_0.5"],s=8,color="white",
                edgecolor="#444444",linewidth=0.4,alpha=0.7,zorder=4)
for i,v in enumerate(m05): axA.text(i,v+ci05[i]+2,f"{v:.0f}%",ha="center",fontsize=8.5,fontweight="bold")
axA.set_xticks(x); axA.set_xticklabels([LAB[c] for c in ORD],fontsize=8.5)
axA.set_ylabel("% reads classified bacterial"); axA.set_ylim(0,108)
axA.set_title("BBERT bacterial-classification rate by category  (mean of ≈50 genomes ± 95% CI)",fontsize=10.5)
axA.spines[["top","right"]].set_visible(False)
hA,_=axA.get_legend_handles_labels()
hA.append(Line2D([0],[0],marker='o',color='w',markerfacecolor='white',markeredgecolor='#444',markersize=6,label='per-genome'))
axA.legend(handles=hA,frameon=False,fontsize=7.5,loc="upper right")
axA.text(-0.06,1.07,"A",transform=axA.transAxes,fontsize=13,fontweight="bold")

# ---- Panels B,C : per-gene lollipops (multi-genome named genes) ----
NAMED=re.compile(r'^(orf|hypothetical|ycf\d|ycf[0-9])')
def gene_panel(ax,cat_name,letter,title):
    s=rk[(rk.category==cat_name)&(rk.n_genomes>=3)&(~rk.gene.str.match(NAMED))].sort_values("pct_bact_0.5").copy()
    if len(s)>24: s=pd.concat([s.head(12),s.tail(12)])
    y=np.arange(len(s))
    for yi,(_,r) in zip(y,s.iterrows()):
        col=FCOL.get(r.fclass,"#BBBBBB")
        ax.hlines(yi,0,r["pct_bact_0.5"],color=col,lw=1.3,alpha=0.85,zorder=2)
        ax.scatter(r["pct_bact_0.5"],yi,s=36,color=col,zorder=3,
                   edgecolor=("black" if r.in_parks else "none"),linewidth=1.2)
    ax.set_yticks(y); ax.set_yticklabels(list(s.gene),fontsize=6.8)
    ax.set_xlim(0,105); ax.set_ylim(-0.7,len(s)-0.3)
    ax.axvline(50,color="#999",ls=":",lw=0.7,zorder=1)
    ax.set_xlabel("% reads bacterial (≥0.5)"); ax.set_title(title,fontsize=10)
    ax.spines[["top","right"]].set_visible(False)
    ax.text(-0.22,1.03,letter,transform=ax.transAxes,fontsize=13,fontweight="bold")
axB=fig.add_subplot(gs[1,0]); gene_panel(axB,"mito","B","Mitochondrial genes\n(≥3 genomes; top/bottom 12)")
axC=fig.add_subplot(gs[1,1]); gene_panel(axC,"chloroplast","C","Chloroplast genes\n(≥3 genomes; top/bottom 12)")
hB=[Line2D([0],[0],marker='o',color='w',markerfacecolor=FCOL["bioenergetic"],markersize=7,label="bioenergetic (OXPHOS / photosynthesis core)"),
    Line2D([0],[0],marker='o',color='w',markerfacecolor=FCOL["informational"],markersize=7,label="informational (ribosomal prot. / RNA pol / EF)"),
    Line2D([0],[0],marker='o',color='w',markerfacecolor=FCOL["other"],markersize=7,label="other (maturase, ccm, transport, ndh, etc.)"),
    Line2D([0],[0],marker='o',color='w',markerfacecolor="w",markeredgecolor="black",markersize=7,label="gene in Parks 108-marker set")]

# ---- Panels D,E : per-genome %bact vs genome GC (compositional reasoning) ----
ggc=pd.read_csv(f"{HERE}/organelle_genome_gc.tsv",sep="\t")
gm=org.merge(ggc,on=["category","organism"],how="inner")
def gc_panel(ax,cat_name,letter,title,color):
    s=gm[gm.category==cat_name].copy()
    rho,p=spearmanr(s.mean_gc,s["pct_bact_0.5"])
    ax.scatter(s.mean_gc,s["pct_bact_0.5"],s=22,color=color,alpha=0.7,edgecolor="white",linewidth=0.4)
    b,a=np.polyfit(s.mean_gc,s["pct_bact_0.5"],1)
    xs=np.linspace(s.mean_gc.min(),s.mean_gc.max(),50); ax.plot(xs,a+b*xs,color="#222",lw=1.2,ls="--")
    ax.set_xlabel("genome mean GC content (%)"); ax.set_ylim(-3,105)
    ax.set_title(title,fontsize=10); ax.spines[["top","right"]].set_visible(False)
    ax.text(0.96,0.96,f"Spearman ρ = {rho:.2f}\np = {p:.0e}\nn = {len(s)} genomes",
            transform=ax.transAxes,ha="right",va="top",fontsize=7.6)
    ax.text(-0.22,1.03,letter,transform=ax.transAxes,fontsize=13,fontweight="bold")
axD=fig.add_subplot(gs[2,0]); gc_panel(axD,"mito","D","Mitochondria: per-genome %bact vs GC",COL["mito"]); axD.set_ylabel("% reads bacterial")
axE=fig.add_subplot(gs[2,1]); gc_panel(axE,"chloroplast","E","Chloroplast: per-genome %bact vs GC",COL["chloroplast"])

fig.legend(handles=hB,frameon=False,fontsize=7.4,loc="lower center",
           bbox_to_anchor=(0.5,-0.035),ncol=2,columnspacing=2.5)
fig.suptitle("Organelle & eukaryotic genes classified as bacterial by BBERT (≈50 genomes/group)",fontsize=12,y=0.997)
for ext in ["pdf","svg","png"]:
    fig.savefig(f"{REV}/organelle_euk_bbert_bact_fraction.{ext}",dpi=300,bbox_inches="tight")
print("wrote figure to",REV)
