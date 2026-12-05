# Campaign, light scenario: 40 whole genomes on ITCCprod

| Annotator | Sources | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 5 | gnomAD AF>=1% | 65 kb | 574 | 291 | 7.6% (5.3-21.0) | **1.92x** | 1.78-2.06 | 1.38-2.21 | 1.90x | 1.94x | 5.5x | 35% | 5.28x |
| fastVEP 0.5.0 | 5 | gnomAD AF>=1% | 1 kb | 574 | 145 | 7.6% (5.3-21.0) | **3.87x** | 3.51-4.11 | 1.78-4.67 | 3.68x | 4.03x | 5.5x | 69% | 2.05x |
| fastVEP 0.5.0 | 5 | cohort | 65 kb | 574 | 299 | 5.1% (3.2-19.5) | **1.86x** | 1.74-2.01 | 1.51-2.23 | 1.88x | 1.81x | 6.4x | 29% | 8.19x |
| fastVEP 0.5.0 | 5 | cohort | 1 kb | 574 | 141 | 5.1% (3.2-19.5) | **4.00x** | 3.71-4.32 | 1.80-4.75 | 3.96x | 4.14x | 6.4x | 63% | 2.90x |
| fastVEP 0.5.0 | 5 | rerun (all hits) | - | 574 | 60 | 0 | **9.71x** | 8.22-10.28 | 6.94-10.71 | 9.75x | 9.69x | 9.7x | 100% | - |
| vep-rs 0.5.0 | 5 | gnomAD AF>=1% | - | 2500 | 382 | 7.6% (5.3-21.0) | **6.46x** | 5.99-7.48 | 2.53-9.57 | 6.15x | 7.17x | 10.8x | 60% | 1.79x |
| vep-rs 0.5.0 | 5 | cohort | - | 2500 | 303 | 5.1% (3.2-19.5) | **8.27x** | 7.26-9.16 | 2.73-12.60 | 7.72x | 9.13x | 14.7x | 56% | 2.00x |
| vep-rs 0.5.0 | 5 | rerun (all hits) | - | 2500 | 41 | 0 | **63.44x** | 59.89-66.18 | 48.68-68.07 | 61.71x | 64.90x | 63.4x | 100% | - |
| Ensembl VEP 116.3 | 5 | gnomAD AF>=1% | - | 11557 | 994 | 7.6% (5.3-21.0) | **11.79x** | 10.35-13.21 | 4.39-17.05 | 10.79x | 13.20x | 12.4x | 95% | 1.05x |
| Ensembl VEP 116.3 | 5 | cohort | - | 11557 | 720 | 5.1% (3.2-19.5) | **15.55x** | 14.06-18.35 | 4.66-23.79 | 14.85x | 18.34x | 18.0x | 88% | 1.16x |
| Ensembl VEP 116.3 | 5 | rerun (all hits) | - | 11557 | 52 | 0 | **222.46x** | 215.24-229.84 | 195.27-236.98 | 221.90x | 224.80x | 222.5x | 100% | - |
| SnpEff 5.4c | 3 | gnomAD AF>=1% | - | 6017 | 732 | 7.6% (5.3-21.0) | **8.51x** | 7.70-9.39 | 4.86-11.59 | 7.76x | 9.35x | 10.7x | 81% | 1.29x |
| SnpEff 5.4c | 3 | cohort | - | 6017 | 611 | 5.1% (3.2-19.5) | **9.68x** | 8.78-10.79 | 4.64-13.55 | 9.27x | 10.75x | 14.6x | 67% | 1.70x |
| SnpEff 5.4c | 3 | rerun (all hits) | - | 6017 | 110 | 0 | **56.02x** | 51.69-62.50 | 46.34-76.51 | 55.44x | 56.02x | 56.0x | 100% | - |

40 whole genomes (20 KPGP, 20 SGDP; GRCh38; 4.53-6.17 M variants), one run per arm, all arms of a genome on one node with the direct run last; median over genomes, IQR and range. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M sites); cohort = the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40); rerun = a cache holding all of the genome's variants. Ideal = D / (R + m D) (every miss costs what one variant costs in the direct run); cost per miss = (C - R) / (m D). peak_gb (tsv): highest node memory in use in any run of the row.
