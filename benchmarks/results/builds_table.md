# Cache builds: cost against the time saved per genome (ITCCprod)

| Scenario | Annotator | Cache | Miss-step blocks | Build, node-hours | Saved per genome, min | Break-even, genomes | Node-days returned, 100 / 1,000 genomes |
|---|---|---|---|---|---|---|---|
| full | fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 0.23 | 5.7 | 2.4 | 0.4 / 4 |
| full | fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | 0.23 | 8.2 | 1.7 | 0.6 / 6 |
| full | fastVEP 0.5.0 | cohort | 65 kb | 0.27 | 5.2 | 3.2 | 0.3 / 4 |
| full | fastVEP 0.5.0 | cohort | 1 kb | 0.27 | 8.4 | 2.0 | 0.6 / 6 |
| full | vep-rs 0.5.0 | gnomAD AF>=1% | - | 1.51 | 40.2 | 2.3 | 2.7 / 28 |
| full | vep-rs 0.5.0 | cohort | - | 1.81 | 41.4 | 2.6 | 2.8 / 29 |
| full | Ensembl VEP 116.3 | gnomAD AF>=1% | - | 10.12 | 222.0 | 2.7 | 15.0 / 154 |
| full | Ensembl VEP 116.3 | cohort | - | 11.15 | 227.2 | 2.9 | 15.3 / 157 |
| full | SnpEff 5.4c | gnomAD AF>=1% | - | 8.93 | 88.5 | 6.0 | 5.8 / 61 |
| full | SnpEff 5.4c | cohort | - | 9.68 | 90.3 | 6.4 | 5.9 / 62 |
| light | fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 0.19 | 4.7 | 2.4 | 0.3 / 3 |
| light | fastVEP 0.5.0 | gnomAD AF>=1% | 1 kb | 0.19 | 7.1 | 1.6 | 0.5 / 5 |
| light | fastVEP 0.5.0 | cohort | 65 kb | 0.23 | 4.5 | 3.0 | 0.3 / 3 |
| light | fastVEP 0.5.0 | cohort | 1 kb | 0.23 | 7.2 | 1.9 | 0.5 / 5 |
| light | vep-rs 0.5.0 | gnomAD AF>=1% | - | 1.21 | 35.8 | 2.0 | 2.4 / 25 |
| light | vep-rs 0.5.0 | cohort | - | 1.46 | 36.9 | 2.4 | 2.5 / 26 |
| light | Ensembl VEP 116.3 | gnomAD AF>=1% | - | 8.42 | 176.8 | 2.9 | 11.9 / 122 |
| light | Ensembl VEP 116.3 | cohort | - | 9.27 | 181.5 | 3.1 | 12.2 / 126 |
| light | SnpEff 5.4c | gnomAD AF>=1% | - | 9.42 | 88.2 | 6.4 | 5.7 / 61 |
| light | SnpEff 5.4c | cohort | - | 10.14 | 89.6 | 6.8 | 5.8 / 62 |
| vanilla | fastVEP 0.5.0 | gnomAD AF>=1% | 65 kb | 0.07 | 1.0 | 4.4 | 0.1 / 1 |
| vanilla | fastVEP 0.5.0 | cohort | 65 kb | 0.08 | 1.0 | 4.8 | 0.1 / 1 |
| vanilla | vep-rs 0.5.0 | gnomAD AF>=1% | - | 0.05 | 0.8 | 3.8 | 0.1 / 1 |
| vanilla | vep-rs 0.5.0 | cohort | - | 0.06 | 0.9 | 3.8 | 0.1 / 1 |
| vanilla | Ensembl VEP 116.3 | gnomAD AF>=1% | - | 6.03 | 127.2 | 2.8 | 8.6 / 88 |
| vanilla | Ensembl VEP 116.3 | cohort | - | 6.68 | 129.8 | 3.1 | 8.7 / 90 |
| vanilla | SnpEff 5.4c | gnomAD AF>=1% | - | 8.10 | 83.3 | 5.8 | 5.5 / 58 |
| vanilla | SnpEff 5.4c | cohort | - | 8.70 | 84.2 | 6.2 | 5.5 / 58 |

Build = annotating the cache's sites with the scenario's pipeline, in parts of about 1.3-1.6 M records, each on one exclusive node with 16 threads. AF >= 1% cache: the 18,869,857 blueprint sites. Cohort cache: plus the 1,737,596 sites of the 6 training genomes beyond the blueprint, costed at the time per record of all 10,170,952 annotated sites beyond the blueprint. Saved = median over the 40 genomes of D - C (each run on its own node, 8 threads); break-even = build / saved; returned = (genomes x saved - build) in node-days. fastVEP's 1 kb rows use the same cache; preparing its 1 kb source copy is not included.
