# Calibration: the same 6 genomes on two CPU generations

| Annotator | Cache | Miss-step blocks | Speed-up ITCCprod | Speed-up ITCCdev | Direct (s) prod / dev | Cached (s) prod / dev | dev faster, direct | dev faster, cached |
|---|---|---|---|---|---|---|---|---|
| fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 1.95x | 1.36x | 698 / 264 | 373 / 196 | 2.63x | 1.87x |
| fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | 3.26x | 2.59x | 698 / 264 | 200 / 100 | 2.63x | 1.98x |
| fastVEP 0.5.0 | cohort | 65 kb | 1.86x | 1.38x | 698 / 264 | 371 / 192 | 2.63x | 1.89x |
| fastVEP 0.5.0 | cohort | 1 kb | 3.54x | 2.77x | 698 / 264 | 186 / 94 | 2.63x | 1.97x |
| fastVEP 0.5.0 | rerun (all hits) | - | 11.17x | 7.26x | 698 / 264 | 62 / 36 | 2.63x | 1.71x |
| vep-rs 0.5.0 | gnomAD AF>=1% | - | 6.46x | 5.08x | 2859 / 1186 | 444 / 234 | 2.41x | 1.91x |
| vep-rs 0.5.0 | cohort | - | 8.81x | 6.54x | 2859 / 1186 | 327 / 182 | 2.41x | 1.80x |
| vep-rs 0.5.0 | rerun (all hits) | - | 58.87x | 42.93x | 2859 / 1186 | 49 / 28 | 2.41x | 1.76x |
| Ensembl VEP 116.3 | gnomAD AF>=1% | - | 10.76x | 10.85x | 15070 / 8021 | 1371 / 718 | 1.84x | 1.87x |
| Ensembl VEP 116.3 | cohort | - | 15.01x | 15.38x | 15070 / 8021 | 985 / 506 | 1.84x | 1.88x |
| Ensembl VEP 116.3 | rerun (all hits) | - | 241.39x | 255.30x | 15070 / 8021 | 62 / 32 | 1.84x | 1.99x |
| SnpEff 5.4c | gnomAD AF>=1% | - | 7.07x | 6.79x | 6022 / 3120 | 853 / 445 | 1.94x | 1.85x |
| SnpEff 5.4c | cohort | - | 8.29x | 7.71x | 6022 / 3120 | 722 / 392 | 1.94x | 1.84x |
| SnpEff 5.4c | rerun (all hits) | - | 53.55x | 50.12x | 6022 / 3120 | 116 / 64 | 1.94x | 1.82x |

ITCCprod: Intel Xeon (Broadwell), ITCCdev: AMD EPYC (Rome); both 16 cores per node, 8 annotator threads, full scenario, one run per arm. Genomes: KPGP-00086, KPGP-00128, LP6005442-DNA_B03, LP6005443-DNA_A07, LP6005677-DNA_G01, LP6005592-DNA_C05 (5.3-21% misses against the AF>=1% cache). Medians over the 6 genomes.
