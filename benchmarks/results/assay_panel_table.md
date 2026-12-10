# Panels: the 40 genomes restricted to the ACMG SF v3.3 CDS (pad 20) (full scenario), on ITCCprod

| Annotator | Sources | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 11 | gnomAD AF>=1% | 65 kb | 7 | 6 | 8.1% (1.4-29.1) | **1.07x** | 1.03-1.12 | 0.89-1.17 | 1.09x | 1.07x | 1.1x | 101% | 0.91x |
| fastVEP 0.5.0 | 11 | gnomAD AF>=1% | 1 kb | 7 | 15 | 8.1% (1.4-29.1) | **0.43x** | 0.41-0.44 | 0.37-0.50 | 0.43x | 0.42x | 1.1x | 39% | 19.28x |
| fastVEP 0.5.0 | 11 | cohort | 65 kb | 7 | 6 | 6.5% (1.4-29.1) | **1.08x** | 1.05-1.12 | 0.94-1.28 | 1.09x | 1.07x | 1.1x | 99% | 1.09x |
| fastVEP 0.5.0 | 11 | cohort | 1 kb | 7 | 15 | 6.5% (1.4-29.1) | **0.43x** | 0.41-0.45 | 0.39-0.46 | 0.43x | 0.42x | 1.1x | 39% | 22.45x |
| fastVEP 0.5.0 | 11 | rerun (all hits) | - | 7 | 6 | 0 | **1.20x** | 1.16-1.23 | 1.07-1.31 | 1.20x | 1.19x | 1.2x | 100% | - |
| vep-rs 0.5.0 | 11 | gnomAD AF>=1% | - | 14 | 13 | 8.1% (1.4-29.1) | **1.11x** | 1.05-1.19 | 0.94-1.37 | 1.11x | 1.11x | 1.5x | 78% | 3.63x |
| vep-rs 0.5.0 | 11 | cohort | - | 14 | 13 | 6.5% (1.4-29.1) | **1.15x** | 1.09-1.20 | 0.93-1.59 | 1.13x | 1.16x | 1.5x | 78% | 4.12x |
| vep-rs 0.5.0 | 11 | rerun (all hits) | - | 14 | 8 | 0 | **1.69x** | 1.64-1.75 | 1.49-1.85 | 1.70x | 1.69x | 1.7x | 100% | - |
| Ensembl VEP 116.3 | 11 | gnomAD AF>=1% | - | 48 | 20 | 8.1% (1.4-29.1) | **2.34x** | 2.00-2.68 | 1.35-4.75 | 2.17x | 2.56x | 5.0x | 49% | 3.62x |
| Ensembl VEP 116.3 | 11 | cohort | - | 48 | 19 | 6.5% (1.4-29.1) | **2.39x** | 2.23-2.94 | 1.37-4.75 | 2.35x | 2.75x | 5.4x | 50% | 4.06x |
| Ensembl VEP 116.3 | 11 | rerun (all hits) | - | 48 | 5 | 0 | **8.75x** | 8.28-9.23 | 7.23-10.30 | 8.97x | 8.65x | 8.8x | 100% | - |
| SnpEff 5.4c | 8 | gnomAD AF>=1% | - | 111 | 92 | 8.1% (1.4-29.1) | **1.22x** | 1.14-1.28 | 1.03-1.39 | 1.20x | 1.23x | 1.2x | 107% | 0.38x |
| SnpEff 5.4c | 8 | cohort | - | 111 | 93 | 6.5% (1.4-29.1) | **1.21x** | 1.14-1.28 | 1.07-1.42 | 1.21x | 1.22x | 1.2x | 104% | 0.47x |
| SnpEff 5.4c | 8 | rerun (all hits) | - | 111 | 87 | 0 | **1.27x** | 1.22-1.33 | 1.16-1.41 | 1.27x | 1.27x | 1.3x | 100% | - |

40 genomes (20 KPGP, 20 SGDP; GRCh38; 205-345 variants), 3 repeats per arm (time = their median), all arms of a genome on one node with the direct run last after untimed warm-up runs (the direct run; fastVEP also its 1 kb arm); median over genomes, IQR and range. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M sites); cohort = the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40); rerun = a cache holding all of the genome's variants. Ideal = D / (R + m D) (every miss costs what one variant costs in the direct run); cost per miss = (C - R) / (m D). peak_gb (tsv): highest node memory in use in any run of the row.
