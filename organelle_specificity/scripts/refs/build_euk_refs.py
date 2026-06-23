import os, re, glob, random
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
random.seed(11)
acc2org={l.split("\t")[0]:l.rstrip("\n").split("\t")[1] for l in open("refs2/euk_accessions.tsv")}
base="refs2/euk/euk_dl/ncbi_dataset/data"; bdir="refs2/busco"
CAP_SCG=40; CAP_NEG=40
scg_nt=[]; neg_nt=[]
scg_man=["cds_id\tcategory\torganism\tbusco_id\tprotein_id\tnt_len"]
neg_man=["cds_id\tcategory\torganism\tgene\tprotein_id\tnt_len"]
sc=0; nc=0; n_geno=0
for acc,org in acc2org.items():
    scdir=f"{bdir}/{acc}_busco/run_eukaryota_odb10/busco_sequences/single_copy_busco_sequences"
    cdsf=f"{base}/{acc}/cds_from_genomic.fna"
    if not os.path.isdir(scdir) or not os.path.exists(cdsf): 
        print("skip(no busco/cds):",acc); continue
    n_geno+=1
    # map protein_id -> nucleotide seq
    pid2nt={}; pid2gene={}
    for r in SeqIO.parse(cdsf,"fasta"):
        m=re.search(r'\[protein_id=([^\]]+)\]',r.description)
        if not m: continue
        if set(str(r.seq).upper())-set("ACGTN"): continue
        pid2nt[m.group(1)]=r.seq
        g=re.search(r'\[gene=([^\]]+)\]',r.description); pid2gene[m.group(1)]=g.group(1) if g else "NA"
    # SCG: each single_copy .faa header -> protein id
    scg_pids=set()
    faas=sorted(glob.glob(f"{scdir}/*.faa"))
    random.shuffle(faas)
    taken=0
    for f in faas:
        bid=os.path.basename(f).replace(".faa","")
        hdr=open(f).readline().lstrip(">").split()[0].strip()
        pid=hdr
        if pid not in pid2nt:
            # try version-insensitive match
            cand=[k for k in pid2nt if k.split(".")[0]==pid.split(".")[0]]
            if not cand: continue
            pid=cand[0]
        scg_pids.add(pid)
        if taken<CAP_SCG and len(pid2nt[pid])>=150:
            sc+=1; cid=f"escg{sc:05d}"
            scg_nt.append(SeqRecord(pid2nt[pid],id=cid,description=f"euk_scg|{org}|{bid}"))
            scg_man.append(f"{cid}\teuk_scg\t{org}\t{bid}\t{pid}\t{len(pid2nt[pid])}"); taken+=1
    # NEG control: random non-SCG CDS
    pool=[(pid,seq) for pid,seq in pid2nt.items() if pid not in scg_pids and len(seq)>=150]
    random.shuffle(pool)
    for pid,seq in pool[:CAP_NEG]:
        nc+=1; cid=f"eneg{nc:05d}"
        neg_nt.append(SeqRecord(seq,id=cid,description=f"euk_negctrl|{org}|{pid2gene.get(pid,'NA')}"))
        neg_man.append(f"{cid}\teuk_negctrl\t{org}\t{pid2gene.get(pid,'NA')}\t{pid}\t{len(seq)}")
SeqIO.write(scg_nt,"refs2/euk_scg_cds.fna","fasta")
SeqIO.write(neg_nt,"refs2/euk_negctrl_cds.fna","fasta")
open("refs2/euk_scg_cds_manifest.tsv","w").write("\n".join(scg_man)+"\n")
open("refs2/euk_negctrl_cds_manifest.tsv","w").write("\n".join(neg_man)+"\n")
print(f"genomes used: {n_geno}; euk_scg: {len(scg_nt)} CDS; euk_negctrl: {len(neg_nt)} CDS")
