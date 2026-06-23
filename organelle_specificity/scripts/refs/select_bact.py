import json, subprocess, sys
PHYLA={"Pseudomonadota":8,"Bacillota":7,"Actinomycetota":6,"Bacteroidota":5,
 "Cyanobacteriota":4,"Spirochaetota":3,"Acidobacteriota":3,"Planctomycetota":3,
 "Verrucomicrobiota":2,"Deinococcota":2,"Thermotogota":2,"Campylobacterota":3,
 "Chloroflexota":2,"Fusobacteriota":2}
TARGET=52
def summary(taxon):
    cmd=["conda","run","-n","datasets","datasets","summary","genome","taxon",taxon,
         "--assembly-level","complete","--reference","--as-json-lines"]
    p=subprocess.run(cmd,capture_output=True,text=True)
    return [json.loads(l) for l in p.stdout.splitlines() if l.strip().startswith("{")]
seen=set(); picks=[]
for taxon,n in PHYLA.items():
    got=0
    for d in summary(taxon):
        if len(picks)>=TARGET: break
        acc=d.get("accession",""); org=d["organism"]["organism_name"]; genus=org.split()[0]
        if not acc.startswith("GCF_") or genus in seen: continue
        seen.add(genus); picks.append((acc,org.replace(" ","_").replace("/","_"))); got+=1
        if got>=n: break
    print(f"{taxon}: {got}",file=sys.stderr)
    if len(picks)>=TARGET: break
with open("refs2/bact_accessions.tsv","w") as f:
    for acc,org in picks: f.write(f"{acc}\t{org}\n")
print(f"TOTAL bact picks: {len(picks)}",file=sys.stderr)
