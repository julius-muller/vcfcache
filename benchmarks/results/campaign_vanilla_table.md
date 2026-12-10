# Campaign, vanilla scenario: 40 whole genomes on ITCCprod

| Annotator | Sources | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 0 | gnomAD AF>=1% | 65 kb | 117 | 60 | 7.6% (5.3-21.0) | **2.00x** | 1.92-2.11 | 1.63-2.23 | 1.98x | 2.00x | 1.9x | 102% | 0.85x |
| fastVEP 0.5.0 | 0 | cohort | 65 kb | 117 | 58 | 5.1% (3.2-19.5) | **2.00x** | 1.97-2.09 | 1.71-2.27 | 1.98x | 2.04x | 2.0x | 99% | 1.04x |
| fastVEP 0.5.0 | 0 | rerun (all hits) | - | 117 | 52 | 0 | **2.31x** | 2.23-2.37 | 1.87-2.54 | 2.27x | 2.36x | 2.3x | 100% | - |
| vep-rs 0.5.0 | 0 | gnomAD AF>=1% | - | 98 | 49 | 7.6% (5.3-21.0) | **2.06x** | 1.78-2.21 | 1.48-2.43 | 2.11x | 1.89x | 2.4x | 85% | 1.99x |
| vep-rs 0.5.0 | 0 | cohort | - | 98 | 43 | 5.1% (3.2-19.5) | **2.24x** | 2.15-2.32 | 1.77-2.47 | 2.22x | 2.30x | 2.6x | 87% | 2.18x |
| vep-rs 0.5.0 | 0 | rerun (all hits) | - | 98 | 32 | 0 | **3.02x** | 2.94-3.06 | 2.68-3.43 | 3.04x | 3.01x | 3.0x | 100% | - |
| Ensembl VEP 116.3 | 0 | gnomAD AF>=1% | - | 8201 | 648 | 7.6% (5.3-21.0) | **12.43x** | 10.56-13.94 | 4.42-17.96 | 11.02x | 13.91x | 12.4x | 101% | 0.99x |
| Ensembl VEP 116.3 | 0 | cohort | - | 8201 | 517 | 5.1% (3.2-19.5) | **15.75x** | 13.99-18.57 | 4.68-23.54 | 14.55x | 18.46x | 18.0x | 88% | 1.15x |
| Ensembl VEP 116.3 | 0 | rerun (all hits) | - | 8201 | 38 | 0 | **218.40x** | 212.47-221.19 | 187.49-230.35 | 218.35x | 218.45x | 218.4x | 100% | - |
| SnpEff 5.4c | 0 | gnomAD AF>=1% | - | 5697 | 629 | 7.6% (5.3-21.0) | **8.53x** | 7.89-11.12 | 5.13-13.89 | 8.17x | 11.06x | 10.8x | 90% | 1.14x |
| SnpEff 5.4c | 0 | cohort | - | 5697 | 539 | 5.1% (3.2-19.5) | **10.28x** | 9.05-13.39 | 5.33-16.07 | 9.56x | 13.30x | 15.0x | 75% | 1.45x |
| SnpEff 5.4c | 0 | rerun (all hits) | - | 5697 | 94 | 0 | **60.54x** | 55.79-67.92 | 46.65-81.35 | 60.68x | 60.15x | 60.5x | 100% | - |

40 whole genomes (20 KPGP, 20 SGDP; GRCh38; 4.53-6.17 M variants), one run per arm, all arms of a genome on one node with the direct run last; median over genomes, IQR and range. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M sites); cohort = the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40); rerun = a cache holding all of the genome's variants. Ideal = D / (R + m D) (every miss costs what one variant costs in the direct run); cost per miss = (C - R) / (m D). peak_gb (tsv): highest node memory in use in any run of the row.
