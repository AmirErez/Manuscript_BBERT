import json, subprocess, sys
TAXA = {
 "Saccharomycetes":8,"Eurotiomycetes":4,"Sordariomycetes":4,"Tremellomycetes":3,
 "Microsporidia":5,"Apicomplexa":5,"Kinetoplastida":3,"Trebouxiophyceae":3,
 "Mucoromycota":3,"Chytridiomycota":2,"Dothideomycetes":3,"Agaricomycetes":3,
 "Fornicata":2,"Amoebozoa":3,"Leotiomycetes":3,"Schizosaccharomycetes":2,
 "Ustilaginomycetes":2,"Chlorophyceae":2,"Mamiellophyceae":2,"Heterolobosea":1,
 "Cryptophyceae":1,"Pucciniomycotina":2,
}
SIZE_MAX=60e6; TARGET=52
def summary(taxon):
    cmd=["conda","run","-n","datasets","datasets","summary","genome","taxon",taxon,
         "--annotated","--as-json-lines"]
    p=subprocess.run(cmd,capture_output=True,text=True)
    return [json.loads(l) for l in p.stdout.splitlines() if l.strip().startswith("{")]
seen=set(); picks=[]
for taxon,n in TAXA.items():
    got=0
    for d in summary(taxon):
        if len(picks)>=TARGET: break
        acc=d.get("accession","")
        org=d["organism"]["organism_name"]; genus=org.split()[0]
        try: size=int(d.get("assembly_stats",{}).get("total_sequence_length",0))
        except: size=0
        if not acc.startswith("GCF_") or "annotation_info" not in d: continue
        if size==0 or size>SIZE_MAX or genus in seen: continue
        seen.add(genus); picks.append((acc,org.replace(" ","_").replace("/","_"),size)); got+=1
        if got>=n: break
    print(f"{taxon}: {got}",file=sys.stderr)
    if len(picks)>=TARGET: break
with open("refs2/euk_accessions.tsv","w") as f:
    for acc,org,size in picks: f.write(f"{acc}\t{org}\t{size}\n")
print(f"TOTAL euk picks: {len(picks)}",file=sys.stderr)
