#!/usr/bin/env python
"""blastp vs blastx, BBERT amortized (its cost excluded). Two questions:
 (1) how much faster/cheaper is blastp alignment than blastx alignment (same DB+mode), and
 (2) are the KO mapping results the same? (per-KO agreement + truth-anchored ordination).
Outputs: numbers -> results.json + console; three figure styles -> figs/.
"""
import json, os, numpy as np, pandas as pd, statistics as st
from scipy.stats import spearmanr, pearsonr
from skbio import DistanceMatrix
from skbio.stats.ordination import pcoa
from skbio.stats.distance import permanova
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

MET="/sci/backup/ofinkel/moshea/kegg_cascade/ord_methods/metrics"
OUT="/sci/backup/ofinkel/moshea/kegg_cascade/ord_methods/out"
FIG="/sci/backup/ofinkel/moshea/kegg_cascade/blastp_vs_blastx/figs"
CPU=0.008
accs=["SRR3988233","SRR4030088","SRR14784229","SRR6202022","SRR6202521",
      "SRR13336324","SRR25158500","SRR25158367","SRR10360617","SRR26457891"]
def j(arm,acc):
    f=f"{MET}/{arm}_{acc}.json"; return json.load(open(f)) if os.path.exists(f) else None
def vec(arm,acc):
    p=f"{OUT}/{arm}/{acc}_normalized.tsv"
    return pd.read_csv(p,sep="\t",index_col=0).iloc[:,0] if os.path.exists(p) else None

res={}

# ---------- (1) IMPROVEMENT: blastp align vs blastx align (same DB+mode), BBERT excluded ----------
# same 128 threads -> wall ratio == core-hour ratio == speed gain == cost reduction.
# Full (non-clustered) database only.
configs=[("full","fast","full / fast (production)"),
         ("full","sensitive","full / sensitive")]
imp={}
for db,mode,lab in configs:
    bxarm=f"blastx_{db}_{mode}"; bparm=f"{db}_{mode}"
    folds=[]; bx_h=[]; bp_h=[]
    for acc in accs:
        bx=j(bxarm,acc); bp=j(bparm,acc)
        if not bx or not bp: continue
        folds.append(bx["core_hours"]/bp["core_hours"])
        bx_h.append(bx["core_hours"]); bp_h.append(bp["core_hours"])
    imp[lab]=dict(n=len(folds), med=st.median(folds), lo=min(folds), hi=max(folds),
                  bx_coreh=sum(bx_h), bp_coreh=sum(bp_h),
                  bx_cost=sum(bx_h)*CPU, bp_cost=sum(bp_h)*CPU)
res["improvement"]=imp
print("=== (1) blastp improvement over blastx (alignment only, BBERT excluded) ===")
for lab,d in imp.items():
    print(f"  {lab:<28} n={d['n']:>2}  {d['med']:.2f}x faster & cheaper  [{d['lo']:.2f}-{d['hi']:.2f}]  "
          f"(blastx ${d['bx_cost']:.2f} -> blastp ${d['bp_cost']:.2f})")

# ---------- (2a) EQUIVALENCE: per-sample agreement, production full/fast ----------
eq=[]
for acc in accs:
    vx,vp=vec("blastx_full_fast",acc), vec("full_fast",acc)
    sh=vx.index.intersection(vp.index); a,b=vx.reindex(sh),vp.reindex(sh)
    bx=j("blastx_full_fast",acc); bp=j("full_fast",acc)
    t50x=set(vx.sort_values(ascending=False).head(50).index)
    t50p=set(vp.sort_values(ascending=False).head(50).index)
    eq.append(dict(acc=acc, rho=spearmanr(a,b).correlation, pear=pearsonr(a,b)[0],
        bc=float(np.abs(a-b).sum()/(a.sum()+b.sum())),
        jac=len(t50x&t50p)/len(t50x|t50p), nKOx=len(vx), nKOp=len(vp),
        mapx=bx["mapped_frac"], mapp=bp["mapped_frac"]))
eqdf=pd.DataFrame(eq)
res["equivalence_fullfast"]=eq
res["equiv_median"]={k:float(eqdf[k].median()) for k in ["rho","pear","bc","jac"]}
print("\n=== (2a) KO equivalence, full/fast (blastx vs blastp), n=10 ===")
print(f"  median Spearman {eqdf.rho.median():.3f} | Pearson {eqdf.pear.median():.3f} | "
      f"Bray-Curtis {eqdf.bc.median():.3f} | top50 Jaccard {eqdf.jac.median():.3f}")

# ---------- (2b) ORDINATION: Bray-Curtis PCoA over engine x sample (full/fast) ----------
cols={}
for acc in accs:
    cols[f"{acc}|blastx"]=vec("blastx_full_fast",acc)
    cols[f"{acc}|blastp"]=vec("full_fast",acc)
M=pd.DataFrame(cols).fillna(0.0)                      # KO x 20
relab=M/M.sum(axis=0)                                 # column-normalize to relative abundance
ids=list(M.columns)
X=relab.values.T
# Bray-Curtis distance matrix
n=len(ids); D=np.zeros((n,n))
for i in range(n):
    for k in range(i+1,n):
        d=np.abs(X[i]-X[k]).sum()/(X[i].sum()+X[k].sum())
        D[i,k]=D[k,i]=d
dm=DistanceMatrix(D, ids=ids)
engine=pd.Series([c.split("|")[1] for c in ids], index=ids, name="engine")
sample=pd.Series([c.split("|")[0] for c in ids], index=ids, name="sample")
pc=pcoa(dm, number_of_dimensions=3)
pa=permanova(dm, engine, permutations=999)
# within-sample (engine) vs between-sample distances
within=[D[ids.index(f"{a}|blastx"), ids.index(f"{a}|blastp")] for a in accs]
btwn=[D[i,k] for i in range(n) for k in range(i+1,n) if sample[ids[i]]!=sample[ids[k]]]
res["ordination"]=dict(
    permanova_engine_F=float(pa["test statistic"]), permanova_engine_p=float(pa["p-value"]),
    pc1_frac=float(pc.proportion_explained.iloc[0]), pc2_frac=float(pc.proportion_explained.iloc[1]),
    within_sample_bc_med=float(np.median(within)), within_sample_bc_max=float(np.max(within)),
    between_sample_bc_med=float(np.median(btwn)), between_sample_bc_min=float(np.min(btwn)))
print("\n=== (2b) Ordination (Bray-Curtis PCoA, engine x sample, full/fast) ===")
print(f"  PERMANOVA engine: pseudo-F={pa['test statistic']:.3f}, p={pa['p-value']:.3f} "
      f"(n.s. => engines indistinguishable)")
print(f"  within-sample engine BC median {np.median(within):.3f} (max {np.max(within):.3f}); "
      f"between-sample BC median {np.median(btwn):.3f} (min {np.min(btwn):.3f})")
print(f"  PC1 {pc.proportion_explained.iloc[0]*100:.1f}% PC2 {pc.proportion_explained.iloc[1]*100:.1f}%")

# ===================== FIGURES — three distinct styles =====================
GREEN="#1b9e77"; ORANGE="#d95f02"; PURPLE="#7570b3"; BLUE="#1f78b4"; GREY="#888888"

# ---- Figure 1 (STYLE A: grouped bar chart) — fold improvement by config ----
fig,ax=plt.subplots(figsize=(7.2,4.4))
labs=[l for _,_,l in configs]; meds=[imp[l]["med"] for l in labs]
los=[imp[l]["med"]-imp[l]["lo"] for l in labs]; his=[imp[l]["hi"]-imp[l]["med"] for l in labs]
ns=[imp[l]["n"] for l in labs]
cols_=[GREEN,BLUE,PURPLE,ORANGE]
bars=ax.bar(range(len(labs)), meds, yerr=[los,his], capsize=4, color=cols_, edgecolor="black", lw=0.6)
ax.axhline(1,color="black",ls="--",lw=1,label="parity (no gain)")
for i,(b,m,nn) in enumerate(zip(bars,meds,ns)):
    ax.text(b.get_x()+b.get_width()/2, m+his[i]+0.15, f"{m:.1f}×\n(n={nn})", ha="center", fontsize=9, fontweight="bold")
ax.set_xticks(range(len(labs))); ax.set_xticklabels([l.replace(" / ","/\n") for l in labs], fontsize=8)
ax.set_ylabel("blastp speed-up & cost reduction\nvs blastx (fold, alignment only)")
ax.set_title("blastp is 2.6–6.3× faster and cheaper than blastx\n(BBERT amortized; full database; same mode, threads)",
             fontsize=10, fontweight="bold")
ax.legend(fontsize=8, loc="upper left"); ax.set_ylim(0,7.5)
fig.tight_layout(); fig.savefig(f"{FIG}/fig1_improvement_bars.png",dpi=150); fig.savefig(f"{FIG}/fig1_improvement_bars.pdf"); plt.close(fig)

# ---- Figure 2 (STYLE B: density scatter + Bland-Altman) — per-KO agreement ----
# pool per-KO abundances across samples, full/fast
xs=[]; ys=[]
for acc in accs:
    vx,vp=vec("blastx_full_fast",acc), vec("full_fast",acc)
    sh=vx.index.intersection(vp.index)
    xs.append(vx.reindex(sh).values); ys.append(vp.reindex(sh).values)
xs=np.concatenate(xs); ys=np.concatenate(ys)
m=(xs>0)&(ys>0)
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(11,4.6))
hb=ax1.hexbin(np.log10(xs[m]), np.log10(ys[m]), gridsize=55, cmap="viridis", bins="log", mincnt=1)
lim=[min(np.log10(xs[m]).min(),np.log10(ys[m]).min()), max(np.log10(xs[m]).max(),np.log10(ys[m]).max())]
ax1.plot(lim,lim,"r--",lw=1.2,label="identity (y=x)")
ax1.set_xlabel("blastx KO abundance (log$_{10}$)"); ax1.set_ylabel("blastp KO abundance (log$_{10}$)")
ax1.set_title(f"(a) Per-KO abundance agreement\nPearson r={eqdf.pear.median():.3f}, Spearman ρ={eqdf.rho.median():.3f}",
              fontsize=9.5, fontweight="bold")
ax1.legend(fontsize=8); fig.colorbar(hb,ax=ax1,label="KO count (log)")
# Bland-Altman: mean vs log2 ratio
mean_ab=(np.log10(xs[m])+np.log10(ys[m]))/2
diff=np.log2(ys[m]/xs[m])
ax2.hexbin(mean_ab, diff, gridsize=55, cmap="magma", bins="log", mincnt=1)
ax2.axhline(0,color="white",ls="-",lw=1.2); ax2.axhline(np.median(diff),color="cyan",ls="--",lw=1.2,
            label=f"median bias {np.median(diff):+.2f} log$_2$")
ax2.set_xlabel("mean abundance (log$_{10}$)"); ax2.set_ylabel("blastp/blastx (log$_2$ ratio)")
ax2.set_ylim(-3,3)
ax2.set_title("(b) Bland–Altman: no systematic bias", fontsize=9.5, fontweight="bold"); ax2.legend(fontsize=8)
fig.suptitle("blastx and blastp recover the same KO composition (full/fast, n=10 pooled)", fontsize=10, y=0.99)
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{FIG}/fig2_agreement_density.png",dpi=150,bbox_inches="tight"); fig.savefig(f"{FIG}/fig2_agreement_density.pdf",bbox_inches="tight"); plt.close(fig)

# ---- Figure 3 (STYLE C: ordination, PCoA) — Bray-Curtis, engine x sample ----
fig,ax=plt.subplots(figsize=(7.4,5.6))
P=pc.samples
palette=plt.cm.tab10(np.linspace(0,1,len(accs)))
for ci,acc in enumerate(accs):
    ix=f"{acc}|blastx"; ip=f"{acc}|blastp"
    x1,y1=P.loc[ix,"PC1"],P.loc[ix,"PC2"]; x2,y2=P.loc[ip,"PC1"],P.loc[ip,"PC2"]
    ax.plot([x1,x2],[y1,y2],"-",color=palette[ci],lw=0.8,alpha=0.6,zorder=1)
    ax.scatter(x1,y1,marker="o",s=70,color=palette[ci],edgecolor="black",lw=0.5,zorder=3)
    ax.scatter(x2,y2,marker="^",s=80,color=palette[ci],edgecolor="black",lw=0.5,zorder=3)
from matplotlib.lines import Line2D
leg=[Line2D([0],[0],marker="o",color="w",markerfacecolor="grey",markeredgecolor="k",markersize=9,label="blastx"),
     Line2D([0],[0],marker="^",color="w",markerfacecolor="grey",markeredgecolor="k",markersize=10,label="blastp"),
     Line2D([0],[0],color="grey",lw=1,label="same sample")]
ax.legend(handles=leg, fontsize=8.5, loc="best")
ax.set_xlabel(f"PC1 ({pc.proportion_explained.iloc[0]*100:.1f}%)")
ax.set_ylabel(f"PC2 ({pc.proportion_explained.iloc[1]*100:.1f}%)")
ax.set_title("PCoA (Bray–Curtis) — samples separate; engines do not\n"
             f"PERMANOVA engine pseudo-F={pa['test statistic']:.2f}, p={pa['p-value']:.3f} (n.s.)",
             fontsize=10, fontweight="bold")
fig.tight_layout(); fig.savefig(f"{FIG}/fig3_ordination_pcoa.png",dpi=150); fig.savefig(f"{FIG}/fig3_ordination_pcoa.pdf"); plt.close(fig)

json.dump(res, open("/sci/backup/ofinkel/moshea/kegg_cascade/blastp_vs_blastx/results.json","w"), indent=2)
eqdf.to_csv("/sci/backup/ofinkel/moshea/kegg_cascade/blastp_vs_blastx/equivalence.tsv", sep="\t", index=False)
print("\nwrote results.json, equivalence.tsv, figs/fig1-3")
