# Scaling with cores and memory (ITCCdev)

## KPGP-00128 (4.60 M variants, 8.2% misses against the AF>=1% cache)

| Annotator | Cores | Direct (s) | 1% cache (s) | 1% cache, misses at 1 kb (s) | Rerun (s) | Speed-up 1% | Speed-up 1% at 1 kb | Speed-up rerun |
|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 1 | 707 | 634 | 437 | 291 | 1.11x | 1.62x | 2.43x |
| fastVEP 0.5.0 | 2 | 415 | 398 | 250 | 153 | 1.04x | 1.66x | 2.71x |
| fastVEP 0.5.0 | 4 | 306 | 283 | 159 | 84 | 1.08x | 1.92x | 3.64x |
| fastVEP 0.5.0 | 8 | 256 | 214 | 112 | 46 | 1.20x | 2.30x | 5.60x |
| fastVEP 0.5.0 | 16 | 247 | 185 | 94 | 28 | 1.34x | 2.64x | 8.68x |
| vep-rs 0.5.0 | 1 | 2220 | 641 | - | 198 | 3.46x | - | 11.20x |
| vep-rs 0.5.0 | 2 | 1482 | 373 | - | 108 | 3.98x | - | 13.74x |
| vep-rs 0.5.0 | 4 | 1292 | 295 | - | 61 | 4.38x | - | 21.34x |
| vep-rs 0.5.0 | 8 | 1138 | 242 | - | 35 | 4.70x | - | 32.48x |
| vep-rs 0.5.0 | 16 | 1172 | 227 | - | 22 | 5.17x | - | 53.28x |
| Ensembl VEP 116.3 | 4 | 12869 | 1251 | - | 77 | 10.28x | - | 167.13x |
| Ensembl VEP 116.3 | 8 | 8123 | 778 | - | 43 | 10.44x | - | 189.14x |
| Ensembl VEP 116.3 | 16 | 5519 | 527 | - | 25 | 10.48x | - | 220.75x |
| SnpEff 5.4c | 2 | 6751 | 939 | - | 176 | 7.19x | - | 38.42x |
| SnpEff 5.4c | 4 | 3623 | 561 | - | 104 | 6.46x | - | 34.79x |
| SnpEff 5.4c | 8 | 3075 | 463 | - | 76 | 6.64x | - | 40.59x |
| SnpEff 5.4c | 16 | 2943 | 421 | - | 63 | 6.99x | - | 46.79x |

## LP6005592-DNA_C05 (6.17 M variants, 21.0% misses against the AF>=1% cache)

| Annotator | Cores | Direct (s) | 1% cache (s) | 1% cache, misses at 1 kb (s) | Rerun (s) | Speed-up 1% | Speed-up 1% at 1 kb | Speed-up rerun |
|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | 1 | 872 | 803 | 763 | 367 | 1.09x | 1.14x | 2.38x |
| fastVEP 0.5.0 | 2 | 493 | 456 | 442 | 188 | 1.08x | 1.12x | 2.62x |
| fastVEP 0.5.0 | 4 | 362 | 301 | 304 | 105 | 1.21x | 1.19x | 3.44x |
| fastVEP 0.5.0 | 8 | 292 | 230 | 231 | 59 | 1.27x | 1.27x | 4.97x |
| fastVEP 0.5.0 | 16 | 299 | 219 | 219 | 34 | 1.36x | 1.37x | 8.71x |
| vep-rs 0.5.0 | 1 | 2659 | 1458 | - | 248 | 1.82x | - | 10.72x |
| vep-rs 0.5.0 | 2 | 1803 | 887 | - | 138 | 2.03x | - | 13.09x |
| vep-rs 0.5.0 | 4 | 1535 | 738 | - | 75 | 2.08x | - | 20.44x |
| vep-rs 0.5.0 | 8 | 1384 | 630 | - | 44 | 2.20x | - | 31.09x |
| vep-rs 0.5.0 | 16 | 1359 | 615 | - | 27 | 2.21x | - | 50.16x |
| Ensembl VEP 116.3 | 4 | 17707 | 3823 | - | 99 | 4.63x | - | 178.14x |
| Ensembl VEP 116.3 | 8 | 10755 | 2373 | - | 55 | 4.53x | - | 196.26x |
| Ensembl VEP 116.3 | 16 | 7490 | 1679 | - | 32 | 4.46x | - | 234.80x |
| SnpEff 5.4c | 2 | 9175 | 2030 | - | 197 | 4.52x | - | 46.67x |
| SnpEff 5.4c | 4 | 4572 | 1139 | - | 111 | 4.02x | - | 41.19x |
| SnpEff 5.4c | 8 | 3936 | 908 | - | 82 | 4.34x | - | 48.29x |
| SnpEff 5.4c | 16 | 3798 | 846 | - | 64 | 4.49x | - | 59.43x |

## Memory limits (16 cores, KPGP-00128)

| Annotator | Limit | Direct | 1% cache | 1% cache, misses at 1 kb | Rerun |
|---|---|---|---|---|---|
| fastVEP 0.5.0 | none (node: 31 GB) | 247 s | 185 s | 94 s | 28 s |
| fastVEP 0.5.0 | 16 GB | 252 s | 184 s | 94 s | 27 s |
| fastVEP 0.5.0 | 8 GB | 244 s | 182 s | oom killed | oom killed |
| fastVEP 0.5.0 | 4 GB | oom killed | oom killed | oom killed | 25 s |
| vep-rs 0.5.0 | none (node: 31 GB) | 1172 s | 227 s | - | 22 s |
| vep-rs 0.5.0 | 16 GB | 1135 s | 220 s | - | 24 s |
| vep-rs 0.5.0 | 8 GB | 1232 s | 234 s | - | 23 s |
| vep-rs 0.5.0 | 4 GB | oom killed | oom killed | - | 22 s |
| Ensembl VEP 116.3 | none (node: 31 GB) | 5519 s | 527 s | - | 25 s |
| Ensembl VEP 116.3 | 16 GB | 5700 s | 538 s | - | 26 s |
| Ensembl VEP 116.3 | 8 GB | 5591 s | 537 s | - | 26 s |
| Ensembl VEP 116.3 | 4 GB | 5465 s | 522 s | - | 25 s |

Every process of a run confined to the first n cores (taskset), annotator threads or forks and bcftools threads set to n; memory: Slurm cgroup limit (page cache included). Times are means over the repeats (KPGP-00128: 2 runs at every core count; their spread is in the tsv). Arms of a job run in the order 1% cache, 1 kb, rerun, direct; fastVEP's rerun at 8 GB was killed right after the 1 kb run (probably by its leftover processes): alone it fits in 4 GB.
