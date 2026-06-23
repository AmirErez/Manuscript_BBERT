import os, re, random, glob
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
random.seed(7)
acc2org={}
for l in open("refs2/bact_accessions.tsv"):
    a,o=l.rstrip("\n").split("\t"); acc2org[a]=o
N=20; recs=[]; man=["cds_id\tcategory\torganism\tgene\tproduct\tnt_len"]; cnt=0
base="refs2/bact/bact_dl/ncbi_dataset/data"
for acc,org in acc2org.items():
    f=f"{base}/{acc}/cds_from_genomic.fna"
    if not os.path.exists(f): print("missing",acc); continue
    allr=[r for r in SeqIO.parse(f,"fasta") if len(r.seq)>=150 and not (set(str(r.seq).upper())-set("ACGTN"))]
    random.shuffle(allr)
    for r in allr[:N]:
        cnt+=1; cid=f"bact{cnt:05d}"
        m=re.search(r'\[gene=([^\]]+)\]',r.description); gene=m.group(1) if m else "NA"
        p=re.search(r'\[protein=([^\]]+)\]',r.description); prod=p.group(1) if p else "NA"
        recs.append(SeqRecord(r.seq,id=cid,description=f"bacteria_ctrl|{org}|{gene}"))
        man.append(f"{cid}\tbacteria_ctrl\t{org}\t{gene}\t{prod}\t{len(r.seq)}")
SeqIO.write(recs,"refs2/bacteria_ctrl_cds.fna","fasta")
open("refs2/bacteria_ctrl_cds_manifest.tsv","w").write("\n".join(man)+"\n")
print(f"bacteria_ctrl: {len(recs)} CDS from {len(acc2org)} genomes")
