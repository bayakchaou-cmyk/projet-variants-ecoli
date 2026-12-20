import os
from collections import Counter
import matplotlib.pyplot as plt
from Bio import Entrez, SeqIO

Entrez.email = "kchaoubaya04@gmail.com"
GB = "data/ref.gb"
os.makedirs("figures", exist_ok=True)

if not os.path.exists(GB):
    h = Entrez.efetch(db="nucleotide", id="CP000819.1", rettype="gbwithparts", retmode="text")
    with open(GB, "w") as f:
        f.write(h.read())
    h.close()

record = SeqIO.read(GB, "genbank")
cds = [f for f in record.features if f.type == "CDS"]

variants = []
with open("snk_results/variants.vcf") as f:
    for line in f:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        variants.append((int(c[1]) - 1, c[3], c[4]))

transitions = {frozenset("AG"), frozenset("CT")}
rows, gene_counts = [], Counter()
n_snp = n_indel = n_ti = n_tv = n_in_gene = 0

for pos, ref, alt in variants:
    if len(ref) == 1 and len(alt) == 1:
        vtype = "SNP"
        n_snp += 1
        if frozenset((ref, alt)) in transitions:
            n_ti += 1
        else:
            n_tv += 1
    else:
        vtype = "indel"
        n_indel += 1
    hit = None
    for ft in cds:
        if int(ft.location.start) <= pos < int(ft.location.end):
            hit = ft
            break
    if hit is not None:
        n_in_gene += 1
        q = hit.qualifiers
        tag = q.get("locus_tag", ["?"])[0]
        gene = q.get("gene", [tag])[0]
        prod = q.get("product", ["?"])[0]
        length = int(hit.location.end) - int(hit.location.start)
        gene_counts[(tag, gene, prod, length)] += 1
    else:
        tag = gene = prod = ""
    rows.append((pos + 1, ref, alt, vtype, tag, gene, prod))

with open("results/variants_annotated.csv", "w") as f:
    f.write("position,ref,alt,type,locus_tag,gene,product\n")
    for r in rows:
        f.write(",".join(str(x).replace(",", ";") for x in r) + "\n")

print(f"Variants : {len(variants)} ({n_snp} SNP, {n_indel} indels)")
print(f"Transitions / transversions : {n_ti} / {n_tv} = {n_ti / max(n_tv, 1):.2f}")
print(f"Dans des gènes : {n_in_gene} ({100 * n_in_gene / len(variants):.1f} %), intergénique : {len(variants) - n_in_gene}")
print("Gènes les plus touchés :")
for (tag, gene, prod, length), n in gene_counts.most_common(10):
    print(f"  {gene:10s} {tag:10s} {n:3d} variants, {length:5d} pb : {prod}")

plt.figure(figsize=(10, 4))
plt.hist([v[0] for v in variants], bins=range(0, len(record.seq) + 100000, 100000))
plt.xlabel("Position (pb)")
plt.ylabel("Variants par 100 kb")
plt.title("Distribution des variants le long du génome (REL606)")
plt.tight_layout()
plt.savefig("figures/variants_per_100kb.png", dpi=200)
print("Figure : figures/variants_per_100kb.png")
