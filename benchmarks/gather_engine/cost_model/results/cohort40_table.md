| Annotator | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 692 | 351 | 7.6% (5.3-21.0) | **1.95x** | 1.84-2.05 | 1.57-2.16 | 1.99x | 1.88x | 6.0x | 32% | 5.66x |
| fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | 692 | 193 | 7.6% (5.3-21.0) | **3.55x** | 3.30-3.74 | 1.76-4.56 | 3.40x | 3.70x | 6.0x | 58% | 2.53x |
| fastVEP 0.5.0 | cohort | 65 kb | 692 | 378 | 5.1% (3.2-19.5) | **1.80x** | 1.73-1.90 | 1.61-2.06 | 1.80x | 1.80x | 7.1x | 26% | 9.11x |
| fastVEP 0.5.0 | cohort | 1 kb | 692 | 185 | 5.1% (3.2-19.5) | **3.64x** | 3.46-3.96 | 1.85-4.57 | 3.59x | 3.95x | 7.1x | 52% | 3.59x |
| fastVEP 0.5.0 | rerun (all hits) | - | 692 | 62 | 0 | **11.05x** | 10.93-11.48 | 8.55-11.99 | 11.11x | 11.05x | 11.1x | 100% | - |
| vep-rs 0.5.0 | gnomAD AF>=1% | - | 2818 | 409 | 7.6% (5.3-21.0) | **6.85x** | 6.07-7.71 | 2.74-9.84 | 6.43x | 7.53x | 10.6x | 64% | 1.68x |
| vep-rs 0.5.0 | cohort | - | 2818 | 328 | 5.1% (3.2-19.5) | **8.58x** | 7.82-9.55 | 2.88-12.74 | 8.23x | 9.40x | 14.6x | 60% | 1.93x |
| vep-rs 0.5.0 | rerun (all hits) | - | 2818 | 51 | 0 | **55.98x** | 52.96-58.83 | 43.77-62.30 | 58.05x | 55.20x | 56.0x | 100% | - |
| Ensembl VEP 116.3 | gnomAD AF>=1% | - | 14558 | 1169 | 7.6% (5.3-21.0) | **12.15x** | 10.39-13.45 | 4.52-17.01 | 10.85x | 13.43x | 12.5x | 97% | 1.03x |
| Ensembl VEP 116.3 | cohort | - | 14558 | 871 | 5.1% (3.2-19.5) | **15.80x** | 14.25-18.28 | 4.82-23.84 | 14.73x | 18.26x | 18.1x | 88% | 1.14x |
| Ensembl VEP 116.3 | rerun (all hits) | - | 14558 | 59 | 0 | **242.66x** | 231.13-246.96 | 159.66-264.28 | 243.29x | 239.34x | 242.7x | 100% | - |
| SnpEff 5.4c | gnomAD AF>=1% | - | 5984 | 777 | 7.6% (5.3-21.0) | **8.00x** | 7.14-8.58 | 4.33-10.81 | 7.26x | 8.54x | 10.7x | 75% | 1.40x |
| SnpEff 5.4c | cohort | - | 5984 | 660 | 5.1% (3.2-19.5) | **9.27x** | 8.26-10.29 | 4.44-12.30 | 8.45x | 10.14x | 14.6x | 62% | 1.83x |
| SnpEff 5.4c | rerun (all hits) | - | 5984 | 113 | 0 | **54.22x** | 51.01-60.23 | 46.25-75.51 | 54.92x | 52.02x | 54.2x | 100% | - |

40 whole genomes (20 KPGP, 20 SGDP; GRCh38; 4.53-6.17 M variants), one run per arm, every arm of a genome on one node with the direct run last; median over genomes, IQR and range. Annotator settings and threads as in the three-sample missions. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M sites); cohort = that blueprint plus 6 training genomes (3 KPGP, 3 SGDP; not among the 40); rerun = a cache that holds the genome's own sites. Outputs: fastVEP and vep-rs identical to direct annotation in every arm (digest); Ensembl VEP identical except HGNC_ID in a few hundred records per genome (known VEP bug Ensembl/ensembl-vep#1959); SnpEff identical up to the order of INFO tags. Ideal = D / (R + m D), cost per miss = (C - R) / (m D), as in cost_model_table.md. The .tsv adds peak_gb: the highest node memory in use (GB) in any run of that row, direct run included.
