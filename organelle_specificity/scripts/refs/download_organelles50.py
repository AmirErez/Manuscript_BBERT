import time, sys
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
Entrez.email="moshe.alon@mail.huji.ac.il"

def fetch_clade(term, want, seen_species):
    """esearch, dedup by species, return up to `want` (acc, organism)."""
    h=Entrez.esearch(db="nuccore", term=term, retmax=want*8, sort="relevance")
    r=Entrez.read(h); h.close()
    ids=r["IdList"]
    out=[]
    if not ids: return out
    # esummary in chunks
    for i in range(0,len(ids),100):
        chunk=ids[i:i+100]
        for _try in range(3):
            try:
                hs=Entrez.esummary(db="nuccore", id=",".join(chunk)); rs=Entrez.read(hs); hs.close(); break
            except Exception as e:
                time.sleep(2)
        else: continue
        for x in rs:
            title=x.get("Title",""); acc=x.get("AccessionVersion","")
            org=" ".join(title.split()[:2])
            if org in seen_species: continue
            if int(x.get("Length",0))<5000: continue
            seen_species.add(org); out.append((acc,org))
            if len(out)>=want: return out
        time.sleep(0.4)
    return out

MITO={ '"Mammalia"':6,'"Actinopterygii"':5,'"Aves"':3,'"Insecta"':6,'"Nematoda"':3,
       '"Mollusca"':3,'"Ascomycota"':6,'"Basidiomycota"':3,'"Streptophyta"':7,
       '"Chlorophyta"':3,'"Alveolata"':3,'"Euglenozoa"':2 }
CHLORO={ '"Streptophyta"':16,'"Chlorophyta"':10,'"Rhodophyta"':6,'"Bacillariophyta"':4,
         '"Haptophyta"':2,'"Cryptophyta"':2,'"Euglenida"':2,'"Glaucocystophyceae"':2,
         '"Phaeophyceae"':3,'"Chlorarachniophyceae"':2,'"Eustigmatophyceae"':1 }

def run(clades, organ_terms, outdir, label):
    seen=set(); picks=[]
    for clade,n in clades.items():
        term=f'{clade}[Organism] AND ({organ_terms}) AND complete genome[Title] AND refseq[filter]'
        got=fetch_clade(term,n,seen)
        print(f"  {label} {clade}: {len(got)}/{n}")
        picks+=got
        time.sleep(0.4)
    print(f"{label}: total {len(picks)} genomes")
    man=open(f"refs2/{label}_manifest.tsv","w"); man.write("category\torganism\taccession\tlength\n")
    n_ok=0
    for acc,org in picks:
        orgsafe=org.replace(" ","_").replace("/","_")
        for _try in range(3):
            try:
                hh=Entrez.efetch(db="nuccore",id=acc,rettype="gb",retmode="text")
                rec=SeqIO.read(hh,"genbank"); hh.close(); break
            except Exception as e:
                time.sleep(3)
        else:
            print(f"   FAIL {acc}"); continue
        SeqIO.write(rec,f"{outdir}/{label}__{orgsafe}__{acc}.gb","genbank")
        man.write(f"{label}\t{orgsafe}\t{acc}\t{len(rec.seq)}\n"); n_ok+=1
        time.sleep(0.34)
    man.close(); print(f"{label}: wrote {n_ok} GenBank records")

run(MITO,'mitochondrion[Title]',"refs2/gb_mito","mito")
run(CHLORO,'chloroplast[Title] OR plastid[Title]',"refs2/gb_chloro","chloroplast")
print("ORGANELLE50_DONE")
