# Campaign: the three scenarios side by side (40 whole genomes on ITCCprod)

## Time per genome (median)

| Annotator | Sources (vanilla / light / full) | Direct D, min | vcfcache's own cost R (rerun), s |
|---|---|---|---|
| fastVEP 0.5.0 | 0 / 5 / 11 | 1.9 / 9.6 / 11.5 | 52 / 60 / 62 |
| vep-rs 0.5.0 | 0 / 5 / 11 | 1.6 / 41.7 / 47.0 | 32 / 41 / 51 |
| Ensembl VEP 116.3 | 0 / 5 / 11 | 136.7 / 192.6 / 242.6 | 38 / 52 / 59 |
| SnpEff 5.4c | 0 / 3 / 8 | 95.0 / 100.3 / 99.7 | 94 / 110 / 113 |

## Speed-up D / C and time saved per genome (median)

| Annotator | Cache | Miss-step blocks | Speed-up (vanilla / light / full) | Saved, min (vanilla / light / full) |
|---|---|---|---|---|
| fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 2.00x / 1.92x / 1.95x | 1.0 / 4.7 / 5.7 |
| fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | - / 3.87x / 3.55x | - / 7.1 / 8.2 |
| fastVEP 0.5.0 | cohort | 65 kb | 2.00x / 1.86x / 1.80x | 1.0 / 4.5 / 5.2 |
| fastVEP 0.5.0 | cohort | 1 kb | - / 4.00x / 3.64x | - / 7.2 / 8.4 |
| fastVEP 0.5.0 | rerun (all hits) | - | 2.31x / 9.71x / 11.05x | 1.1 / 8.6 / 10.5 |
| vep-rs 0.5.0 | gnomAD AF>=1% | - | 2.06x / 6.46x / 6.85x | 0.8 / 35.8 / 40.2 |
| vep-rs 0.5.0 | cohort | - | 2.24x / 8.27x / 8.58x | 0.9 / 36.9 / 41.4 |
| vep-rs 0.5.0 | rerun (all hits) | - | 3.02x / 63.44x / 55.99x | 1.1 / 41.0 / 46.1 |
| Ensembl VEP 116.3 | gnomAD AF>=1% | - | 12.43x / 11.79x / 12.15x | 127.2 / 176.8 / 222.0 |
| Ensembl VEP 116.3 | cohort | - | 15.75x / 15.55x / 15.80x | 129.8 / 181.5 / 227.2 |
| Ensembl VEP 116.3 | rerun (all hits) | - | 218.40x / 222.46x / 242.55x | 136.1 / 191.7 / 241.6 |
| SnpEff 5.4c | gnomAD AF>=1% | - | 8.53x / 8.51x / 8.00x | 83.3 / 88.2 / 88.5 |
| SnpEff 5.4c | cohort | - | 10.28x / 9.68x / 9.27x | 84.2 / 89.6 / 90.3 |
| SnpEff 5.4c | rerun (all hits) | - | 60.54x / 56.02x / 54.23x | 93.3 / 98.5 / 97.8 |

Scenarios: vanilla = the annotator alone; light = ClinVar, gnomAD, dbSNP, REVEL and AlphaMissense (SnpEff: the first three); full = the reference pipeline (11 sources, SnpEff 8). fastVEP's 1 kb miss step needs sources, so it has no vanilla arm. Medians over the 40 genomes; saved = D - C per genome. Per-genome values: campaign_<scenario>_table.
