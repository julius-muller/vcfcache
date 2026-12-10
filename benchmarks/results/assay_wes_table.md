# Exomes: the 40 genomes restricted to the Twist core exome (pad 125) (full scenario), on ITCCprod

| Annotator | Sources | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 11 | gnomAD AF>=1% | 65 kb | 245 | 93 | 6.4% (3.8-28.9) | **2.62x** | 2.42-2.83 | 1.36-3.47 | 2.61x | 2.67x | 8.3x | 32% | 4.98x |
| fastVEP 0.5.0 | 11 | gnomAD AF>=1% | 1 kb | 245 | 64 | 6.4% (3.8-28.9) | **3.86x** | 3.60-4.07 | 2.35-4.85 | 3.83x | 4.00x | 8.3x | 48% | 2.98x |
| fastVEP 0.5.0 | 11 | cohort | 65 kb | 245 | 87 | 5.1% (3.1-27.6) | **2.86x** | 2.66-3.07 | 1.32-3.93 | 2.80x | 2.93x | 9.6x | 31% | 5.63x |
| fastVEP 0.5.0 | 11 | cohort | 1 kb | 245 | 58 | 5.1% (3.1-27.6) | **4.22x** | 3.89-4.52 | 2.44-4.96 | 4.22x | 4.23x | 9.6x | 45% | 3.47x |
| fastVEP 0.5.0 | 11 | rerun (all hits) | - | 245 | 14 | 0 | **18.00x** | 17.12-18.95 | 14.15-21.21 | 18.22x | 17.99x | 18.0x | 100% | - |
| vep-rs 0.5.0 | 11 | gnomAD AF>=1% | - | 151 | 35 | 6.4% (3.8-28.9) | **4.31x** | 3.83-4.58 | 2.52-5.27 | 4.09x | 4.41x | 5.9x | 72% | 2.03x |
| vep-rs 0.5.0 | 11 | cohort | - | 151 | 31 | 5.1% (3.1-27.6) | **4.82x** | 4.41-4.99 | 2.62-5.40 | 4.66x | 4.90x | 6.5x | 73% | 2.14x |
| vep-rs 0.5.0 | 11 | rerun (all hits) | - | 151 | 15 | 0 | **9.87x** | 9.39-10.25 | 7.87-11.85 | 9.80x | 9.98x | 9.9x | 100% | - |
| Ensembl VEP 116.3 | 11 | gnomAD AF>=1% | - | 560 | 192 | 6.4% (3.8-28.9) | **2.90x** | 2.76-3.01 | 2.41-3.14 | 2.81x | 2.95x | 11.6x | 25% | 4.94x |
| Ensembl VEP 116.3 | 11 | cohort | - | 560 | 189 | 5.1% (3.1-27.6) | **2.93x** | 2.84-3.03 | 2.47-3.16 | 2.91x | 3.02x | 13.8x | 21% | 6.24x |
| Ensembl VEP 116.3 | 11 | rerun (all hits) | - | 560 | 12 | 0 | **47.39x** | 44.18-49.69 | 41.82-52.06 | 45.02x | 49.08x | 47.4x | 100% | - |
| SnpEff 5.4c | 8 | gnomAD AF>=1% | - | 378 | 196 | 6.4% (3.8-28.9) | **1.92x** | 1.86-2.00 | 1.38-2.17 | 1.90x | 1.95x | 3.1x | 61% | 4.14x |
| SnpEff 5.4c | 8 | cohort | - | 378 | 179 | 5.1% (3.1-27.6) | **2.09x** | 1.97-2.25 | 1.46-2.50 | 2.06x | 2.12x | 3.3x | 64% | 4.35x |
| SnpEff 5.4c | 8 | rerun (all hits) | - | 378 | 93 | 0 | **4.03x** | 3.94-4.18 | 3.59-4.46 | 3.97x | 4.09x | 4.0x | 100% | - |

40 genomes (20 KPGP, 20 SGDP; GRCh38; 74,215-108,539 variants), one run per arm, all arms of a genome on one node with the direct run last after untimed warm-up runs (the direct run; fastVEP also its 1 kb arm); median over genomes, IQR and range. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M sites); cohort = the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40); rerun = a cache holding all of the genome's variants. Ideal = D / (R + m D) (every miss costs what one variant costs in the direct run); cost per miss = (C - R) / (m D). peak_gb (tsv): highest node memory in use in any run of the row.
