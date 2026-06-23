import glob, os, re
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def norm_gene(raw):
    if not raw: return None
    g=raw.strip().lower()
    g=re.sub(r'[^a-z0-9]','',g)            # drop spaces/dashes/underscores
    # ---- synonym normalization ----
    m={
      'coi':'cox1','co1':'cox1','coxi':'cox1','cox1':'cox1','mtco1':'cox1','coxa':'cox1',
      'coii':'cox2','co2':'cox2','coxii':'cox2','cox2':'cox2','mtco2':'cox2',
      'coiii':'cox3','co3':'cox3','coxiii':'cox3','cox3':'cox3','mtco3':'cox3',
      'cytb':'cob','cob':'cob','cytbb':'cob','mtcyb':'cob','cytochromeb':'cob',
      'atpase6':'atp6','atp6':'atp6','atpase8':'atp8','atp8':'atp8','atpase9':'atp9','atp9':'atp9',
    }
    if g in m: return m[g]
    g=re.sub(r'^nd(\d+l?)$', r'nad\1', g)       # nd1->nad1, nd4l->nad4l
    g=re.sub(r'^nadh(\d+l?)$', r'nad\1', g)     # nadh1->nad1
    g=re.sub(r'^sdh', 'sdh', g)
    return g

for cat,gbdir in [("mito","refs2/gb_mito"),("chloroplast","refs2/gb_chloro")]:
    nt=[]; aa=[]; man=["cds_id\tcategory\torganism\taccession\tgene\tgene_raw\tproduct\tnt_len\taa_len"]
    cnt=0
    for gb in sorted(glob.glob(f"{gbdir}/*.gb")):
        _,org,accgb=os.path.basename(gb).split("__"); acc=accgb.replace(".gb","")
        rec=SeqIO.read(gb,"genbank")
        try: _=str(rec.seq)
        except Exception: 
            print(f"  skip {acc} (no ORIGIN seq)"); continue
        for feat in rec.features:
            if feat.type!="CDS": continue
            raw=(feat.qualifiers.get("gene",[None])[0] or feat.qualifiers.get("product",[None])[0]
                 or feat.qualifiers.get("locus_tag",["unknown"])[0])
            gene=norm_gene(raw); product=feat.qualifiers.get("product",["NA"])[0]
            try: seq=Seq(str(feat.extract(rec.seq)))
            except Exception: continue
            if len(seq)<60 or (set(str(seq).upper())-set("ACGTN")): continue
            cnt+=1; cid=f"{cat[:4]}{cnt:05d}"
            nt.append(SeqRecord(seq,id=cid,description=f"{cat}|{org}|{gene}|{acc}"))
            tr=feat.qualifiers.get("translation",[None])[0]
            if tr: prot=Seq(tr)
            else:
                tt=int(feat.qualifiers.get("transl_table",[1])[0])
                prot=seq.translate(table=tt,to_stop=True)
            if len(prot)>=20: aa.append(SeqRecord(prot,id=cid,description=f"{cat}|{org}|{gene}"))
            man.append(f"{cid}\t{cat}\t{org}\t{acc}\t{gene}\t{raw}\t{product}\t{len(seq)}\t{len(prot)}")
    SeqIO.write(nt,f"refs2/{cat}_cds.fna","fasta")
    SeqIO.write(aa,f"refs2/{cat}_cds.faa","fasta")
    open(f"refs2/{cat}_cds_manifest.tsv","w").write("\n".join(man)+"\n")
    print(f"{cat}: {len(nt)} CDS, {len(set(l.split(chr(9))[4] for l in man[1:]))} distinct genes")
