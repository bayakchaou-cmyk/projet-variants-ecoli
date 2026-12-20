# Pipeline d'appel de variants chez Escherichia coli (Snakemake)

Pipeline reproductible qui compare des lectures de séquençage Illumina (SRA SRR2584866, 500 000 paires de lectures)
au génome de référence d'E. coli B REL606 (CP000819.1) : contrôle qualité, alignement, appel et filtrage des variants,
puis annotation par gène.

## Outils
FastQC, BWA-MEM, samtools, bcftools, Snakemake, Biopython (annotation), environnement conda (`environment.yml`).

## Résultats
| Étape | Résultat |
|---|---|
| Lectures alignées | 99,68 % (98,65 % en paires correctes) |
| Variants bruts | 788 |
| Variants filtrés (QUAL >= 30, DP >= 10) | 770 (665 SNP, 105 indels) |
| Transitions / transversions | 612 / 53 = 11,55 |
| Variants dans des gènes (CDS) | 638 (82,9 %) |

Le nombre maximum de variants dans un même gène est de 4 (rhsB) : les variants sont dispersés sur le génome.

![Variants par 100 kb](figures/variants_per_100kb.png)

Fichiers de résultats dans `final/` : `variants.vcf`, `variants_annotated.csv`, `flagstat.txt`.

## Limites
- Un seul échantillon, sous-échantillonné (500 000 premières paires de lectures, couverture d'environ 30x).
- Pas de nettoyage des lectures (trimming) et filtre simple (QUAL et DP uniquement).
- Le rapport transitions/transversions est très élevé : compatible avec un phénotype hypermutateur, mais non vérifié.
- Les régions répétées (par exemple rhsB) peuvent produire des artefacts d'alignement.
- Aucune prédiction d'effet fonctionnel (synonyme / non synonyme).

## Reproduire
```
conda env create -f environment.yml
conda activate variants
fastq-dump -X 500000 --split-files -O data SRR2584866
# télécharger la référence CP000819.1 dans data/ref.fna (NCBI)
snakemake --cores 4
python annotate.py
```
