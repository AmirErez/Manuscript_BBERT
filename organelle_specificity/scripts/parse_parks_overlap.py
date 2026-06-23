import csv
DB="/sci/backup/ofinkel/moshea/kegg_cascade/kofam/db"
# thresholds
thr={}
with open(f"{DB}/ko_list") as f:
    r=csv.DictReader(f, delimiter="\t")
    for row in r:
        try: t=float(row["threshold"])
        except: t=None
        thr[row["knum"]]=(t, row["score_type"])
parks=set(open("annot/parks_kos.txt").read().split())
# parse hmmsearch tblout: pick best passing Parks KO per cds
best={}  # cds -> (KO, score)
with open("annot/organelle_vs_parks.tbl") as f:
    for line in f:
        if line.startswith("#"): continue
        p=line.split()
        if len(p)<9: continue
        cds=p[0]; ko=p[2]
        full_score=float(p[5]); dom_score=float(p[8])
        if ko not in parks: continue
        t,st=thr.get(ko,(None,"full"))
        score = full_score if st=="full" else dom_score
        if t is None or score>=t:
            if cds not in best or score>best[cds][1]:
                best[cds]=(ko, score)
# manifest
man={}
with open("refs/organelle_cds_manifest.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        man[row["cds_id"]]=row
# parks gene names
pgn={}
with open("/sci/backup/ofinkel/moshea/Revision_Figures/parks_scg_nonbac_vs_bac_subset.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        pgn[row["KO"]]=row["gene_name"]
# write overlap (every organelle gene)
out=open("annot/organelle_parks_overlap.tsv","w")
out.write("cds_id\tcategory\torganism\tgene\tproduct\tin_parks\tparks_KO\tparks_gene\thmm_score\n")
n_in=0
for cid,row in man.items():
    if cid in best:
        ko,sc=best[cid]; n_in+=1
        out.write(f"{cid}\t{row['category']}\t{row['organism']}\t{row['gene']}\t{row['product']}\tTrue\t{ko}\t{pgn.get(ko,'')}\t{sc:.1f}\n")
    else:
        out.write(f"{cid}\t{row['category']}\t{row['organism']}\t{row['gene']}\t{row['product']}\tFalse\t\t\t\n")
out.close()
print(f"organelle genes total: {len(man)}; in Parks set: {n_in}")
# summary: distinct (category, gene, KO) overlaps
from collections import Counter
c=Counter()
seen=set()
for cid,(ko,sc) in best.items():
    cat=man[cid]['category']; g=man[cid]['gene']
    key=(cat,g,ko)
    if key not in seen: seen.add(key); c[cat]+=1
print("distinct gene-KO overlaps per category:", dict(c))
print("\nDistinct Parks-overlapping organelle genes (category | gene | KO | parks_gene):")
for cat,g,ko in sorted(seen):
    print(f"  {cat:16s} {g:14s} {ko}  {pgn.get(ko,'')}")
