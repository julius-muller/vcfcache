# Campaign: panel, exome and genome side by side (40 genomes, full scenario, ITCCprod)

Median variants per input: panel 270, exome 81,805, genome 4,825,714.

## Time per input (median)

| Annotator | Direct D (panel / exome / genome) | vcfcache's own cost R, rerun (panel / exome / genome) |
|---|---|---|
| fastVEP 0.5.0 | 7 s / 4 min / 12 min | 6 s / 14 s / 62 s |
| vep-rs 0.5.0 | 14 s / 3 min / 47 min | 8 s / 15 s / 51 s |
| Ensembl VEP 116.3 | 48 s / 9 min / 243 min | 5 s / 12 s / 59 s |
| SnpEff 5.4c | 111 s / 6 min / 100 min | 87 s / 93 s / 113 s |

## Speed-up D / C (median)

| Annotator | Cache | Miss-step blocks | Speed-up (panel / exome / genome) | Saved per input (panel / exome / genome) |
|---|---|---|---|---|
| fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 1.07x / 2.62x / 1.95x | 0 s / 3 min / 6 min |
| fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | 0.43x / 3.86x / 3.55x | -9 s / 3 min / 8 min |
| fastVEP 0.5.0 | cohort | 65 kb | 1.08x / 2.86x / 1.80x | 0 s / 3 min / 5 min |
| fastVEP 0.5.0 | cohort | 1 kb | 0.43x / 4.22x / 3.64x | -9 s / 3 min / 8 min |
| fastVEP 0.5.0 | rerun (all hits) | - | 1.20x / 18.00x / 11.05x | 1 s / 4 min / 10 min |
| vep-rs 0.5.0 | gnomAD AF>=1% | - | 1.11x / 4.31x / 6.85x | 1 s / 113 s / 40 min |
| vep-rs 0.5.0 | cohort | - | 1.15x / 4.82x / 8.58x | 2 s / 118 s / 41 min |
| vep-rs 0.5.0 | rerun (all hits) | - | 1.69x / 9.87x / 55.99x | 6 s / 2 min / 46 min |
| Ensembl VEP 116.3 | gnomAD AF>=1% | - | 2.34x / 2.90x / 12.15x | 27 s / 6 min / 222 min |
| Ensembl VEP 116.3 | cohort | - | 2.39x / 2.93x / 15.80x | 28 s / 6 min / 227 min |
| Ensembl VEP 116.3 | rerun (all hits) | - | 8.75x / 47.39x / 242.55x | 42 s / 9 min / 242 min |
| SnpEff 5.4c | gnomAD AF>=1% | - | 1.22x / 1.92x / 8.00x | 20 s / 3 min / 89 min |
| SnpEff 5.4c | cohort | - | 1.21x / 2.09x / 9.27x | 20 s / 3 min / 90 min |
| SnpEff 5.4c | rerun (all hits) | - | 1.27x / 4.03x / 54.23x | 24 s / 5 min / 98 min |

Exome: the Twist core exome targets padded by 125 bp; panel: the ACMG SF v3.3 genes' MANE Select CDS padded by 20 bp; both cut from each genome. Panels ran 3 times (median taken), exomes and genomes once; exomes and panels after untimed warm-up runs. A negative saving means the cached run took longer. Per-genome values: assay_<assay>_table, campaign_full_table.
