# Published results replicated

Two papers' headline admixture models, rerun on AADR v66.p1 with popmix and
with admixtools2 on the same files (TASKS.md Q7):

- Haak et al. 2015, *Massive migration from the steppe was a source for
  Indo-European languages in Europe*, Nature 522:207. Supplementary
  Information 10: the Yamnaya share of Late Neolithic and Bronze Age
  Germans, modelled as Yamnaya + Esperstedt_MN (Table S10.8), and the
  alternatives of Table S10.5.
- Lazaridis et al. 2016, *Genomic insights into the origin of farming in
  the ancient Near East*, Nature 536:419. Supplementary Information 7: the
  best qpAdm models (Table S7.25); SI4: the admixture graph of Fig. S4.11.

`hardening/replicate/replicate.py` reruns all of it from the AADR files.

## Summary

- **popmix and admixtools2 agree on every model:** weights and p-values
  within 3.4e-12, and the same graph fit (score 35.9641, the same six
  admixture weights). Every difference from the papers below comes from
  the data, not the software.
- **33 of 34 published proportions are within 2 combined standard errors.**
  Haak's headline, Corded Ware ~75% Yamnaya, comes out at 0.744 ± 0.051
  (published 0.764 ± 0.066) on the present-day outgroups and 0.736 ± 0.023
  (published 0.731 ± 0.022) on present-day and ancient ones together (21
  here, 23 in the paper).
- **The one exception splits between collinear sources:** Lazaridis's
  Iran_ChL = Iran_N + CHG + Levant_N gives Iran_N 0.572 here against 0.167
  published (z = +2.6), but Iran_N and CHG together are 0.791 against 0.798,
  and Levant_N 0.209 against 0.202. CHG is two individuals and itself ~72%
  Iran_N (the paper's own CHG model), so the split between them carries
  SEs of ±0.11.
- **The published verdict (p above or below 0.05) holds in 13 of 17
  models.** The four that now fall below 0.05 are Lazaridis's Steppe_EMBA
  (0.057 to 0.024), Anatolia_ChL, Europe_EN and Armenia_EBA, all of which
  use WHG as a source or an outgroup; AADR holds 1 of the paper's 3 WHG
  individuals (below).

## What differs from the papers' data

- **The genotypes.** AADR v66.p1's Human Origins release holds the papers'
  individuals as since reprocessed: 566k SNPs in Haak's Corded Ware model
  where the paper had 354k.
- **Kharia and Onge are not in the public AADR,** so Haak's 15 present-day
  outgroups are 13 here and Lazaridis's O9 is 8. Bougainville is AADR's
  Nasioi; Eskimo is its Eskimo_Naukan and Eskimo_ChaplinSireniki.
- **21 individuals are not found** under the IDs the papers give: 2 of
  Haak's (I0016 of Motala_HG, I0058 of BenzigerodeHeimburg_LN) and 19 of
  Lazaridis's, among them 2 of 3 WHG (I0585, I1507), 5 of 29 Europe_EN, 4 of
  27 Europe_MNChL, 6 of 75 Europe_LNBA and 2 of 28 Steppe_EMBA.
- **HungaryGamba_EN** (one of Haak's ancient outgroups) is taken as Gamba et
  al. 2014's Neolithic individuals NE1-NE7.
- **Ploidy** follows admixtools2's rule (`--pseudohaploid admixtools2`), so
  the two tools read the genotypes alike.

## qpAdm models

Each f4 comes from the genotypes, on the SNPs where every population of
the model has data (`popmix qpadm --f4-snps model`, admixtools2
`qpadm(prefix)`, as in classic qpAdm). *z* is (popmix − published) over the two SEs combined; the
proportion shown is the first source's.

| Paper | Target | First source (+ others) | Right | Published | popmix | z | Published p | popmix p | SNPs |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| Haak 2015 | Corded_Ware_LN | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.764 ± 0.066 | 0.744 ± 0.051 | -0.2 | 0.421 | 0.626 | 565,951 |
| Haak 2015 | Corded_Ware_LN | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.743 ± 0.027 | 0.726 ± 0.027 | -0.4 |  | 0.53 | 245,388 |
| Haak 2015 | Corded_Ware_LN | Yamnaya (+ Esperstedt_MN) | All | 0.731 ± 0.022 | 0.736 ± 0.023 | +0.2 |  | 0.826 | 245,388 |
| Haak 2015 | Karsdorf_LN | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.823 ± 0.128 | 0.896 ± 0.105 | +0.4 |  | 0.73 | 95,358 |
| Haak 2015 | Karsdorf_LN | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.821 ± 0.081 | 0.844 ± 0.066 | +0.2 |  | 0.167 | 44,955 |
| Haak 2015 | Karsdorf_LN | Yamnaya (+ Esperstedt_MN) | All | 0.745 ± 0.064 | 0.822 ± 0.058 | +0.9 |  | 0.568 | 44,955 |
| Haak 2015 | Unetice_EBA | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.543 ± 0.062 | 0.564 ± 0.046 | +0.3 |  | 0.573 | 560,026 |
| Haak 2015 | Unetice_EBA | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.632 ± 0.024 | 0.609 ± 0.025 | -0.7 |  | 5.88e-05 | 244,604 |
| Haak 2015 | Unetice_EBA | Yamnaya (+ Esperstedt_MN) | All | 0.625 ± 0.019 | 0.593 ± 0.020 | -1.1 |  | 0.00886 | 244,604 |
| Haak 2015 | BenzigerodeHeimburg_LN | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.472 ± 0.097 | 0.608 ± 0.078 | +1.1 |  | 0.412 | 416,241 |
| Haak 2015 | BenzigerodeHeimburg_LN | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.650 ± 0.032 | 0.577 ± 0.039 | -1.5 |  | 0.00223 | 189,014 |
| Haak 2015 | BenzigerodeHeimburg_LN | Yamnaya (+ Esperstedt_MN) | All | 0.618 ± 0.026 | 0.577 ± 0.032 | -1.0 |  | 0.0416 | 189,014 |
| Haak 2015 | Bell_Beaker_LN | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.387 ± 0.071 | 0.490 ± 0.054 | +1.2 |  | 0.612 | 556,369 |
| Haak 2015 | Bell_Beaker_LN | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.534 ± 0.030 | 0.494 ± 0.031 | -0.9 |  | 0.000345 | 244,072 |
| Haak 2015 | Bell_Beaker_LN | Yamnaya (+ Esperstedt_MN) | All | 0.555 ± 0.023 | 0.510 ± 0.027 | -1.3 |  | 0.00264 | 244,072 |
| Haak 2015 | Alberstedt_LN | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.422 ± 0.098 | 0.526 ± 0.073 | +0.9 |  | 0.39 | 557,094 |
| Haak 2015 | Alberstedt_LN | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.568 ± 0.040 | 0.570 ± 0.041 | +0.0 |  | 0.00415 | 244,870 |
| Haak 2015 | Alberstedt_LN | Yamnaya (+ Esperstedt_MN) | All | 0.531 ± 0.034 | 0.538 ± 0.037 | +0.1 |  | 0.00755 | 244,870 |
| Haak 2015 | Halberstadt_LBA | Yamnaya (+ Esperstedt_MN) | WorldFoci | 0.556 ± 0.108 | 0.567 ± 0.079 | +0.1 |  | 0.933 | 526,902 |
| Haak 2015 | Halberstadt_LBA | Yamnaya (+ Esperstedt_MN) | 8Ancient | 0.488 ± 0.041 | 0.518 ± 0.039 | +0.5 |  | 0.00548 | 240,897 |
| Haak 2015 | Halberstadt_LBA | Yamnaya (+ Esperstedt_MN) | All | 0.520 ± 0.032 | 0.540 ± 0.034 | +0.4 |  | 0.0348 | 240,897 |
| Haak 2015 | Corded_Ware_LN | Yamnaya (+ Baalberge_MN) | WorldFoci |  | 0.756 ± 0.057 |  | 0.238 | 0.429 | 293,715 |
| Haak 2015 | Corded_Ware_LN | Karelia_HG (+ Baalberge_MN) | WorldFoci |  | 0.347 ± 0.031 |  | 0.179 | 0.546 | 284,303 |
| Haak 2015 | Corded_Ware_LN | Karelia_HG (+ Esperstedt_MN) | WorldFoci |  | 0.364 ± 0.032 |  | 0.707 | 0.871 | 537,704 |
| Lazaridis 2016 | Levant_N | Natufian (+ Anatolia_N) | O9EW | 0.667 ± 0.078 | 0.611 ± 0.093 | -0.5 | 0.205 | 0.292 | 140,205 |
| Lazaridis 2016 | Steppe_EMBA | EHG (+ Iran_ChL) | O9ALNW | 0.568 ± 0.012 | 0.584 ± 0.017 | +0.8 | 0.057 | 0.0237 | 137,242 |
| Lazaridis 2016 | Levant_BA | Levant_N (+ Iran_ChL) | O9ACENSW | 0.557 ± 0.028 | 0.582 ± 0.037 | +0.5 | 0.806 | 0.99 | 129,730 |
| Lazaridis 2016 | Anatolia_ChL | Anatolia_N (+ Iran_ChL) | O9NW | 0.671 ± 0.075 | 0.720 ± 0.104 | +0.4 | 0.116 | 0.0067 | 143,643 |
| Lazaridis 2016 | Europe_EN | Anatolia_N (+ WHG) | O9 | 0.929 ± 0.023 | 0.890 ± 0.031 | -1.0 | 0.25 | 0.0256 | 250,063 |
| Lazaridis 2016 | Europe_MNChL | Anatolia_N (+ WHG) | O9 | 0.779 ± 0.028 | 0.771 ± 0.040 | -0.2 | 0.115 | 0.174 | 250,038 |
| Lazaridis 2016 | Europe_LNBA | Europe_MNChL (+ Steppe_EMBA) | O9 | 0.469 ± 0.016 | 0.437 ± 0.018 | -1.4 | 0.237 | 0.406 | 395,280 |
| Lazaridis 2016 | CHG | Iran_N (+ WHG, EHG) | O9LN | 0.716 ± 0.060 | 0.630 ± 0.075 | -0.9 | 0.452 | 0.841 | 130,129 |
| Lazaridis 2016 | Iran_ChL | Iran_N (+ CHG, Levant_N) | O9ENSW | 0.167 ± 0.103 | 0.572 ± 0.115 | +2.6 | 0.267 | 0.0942 | 127,924 |
| Lazaridis 2016 | SHG | EHG (+ WHG) | O9 | 0.429 ± 0.030 | 0.462 ± 0.038 | +0.7 | 0.138 | 0.0833 | 244,433 |
| Lazaridis 2016 | Steppe_MLBA | Steppe_EMBA (+ Europe_MNChL) | O9 | 0.684 ± 0.021 | 0.718 ± 0.022 | +1.1 | 0.412 | 0.449 | 395,275 |
| Lazaridis 2016 | Armenia_EBA | CHG (+ Anatolia_N) | O9EILNSW | 0.603 ± 0.030 | 0.628 ± 0.039 | +0.5 | 0.12 | 0.0191 | 127,531 |
| Lazaridis 2016 | WHG | Switzerland_HG (+ EHG) | O9 | 0.933 ± 0.037 | 0.933 ± 0.054 | +0.0 | 0.435 | 0.357 | 246,294 |

## Lazaridis 2016 admixture graph (Fig. S4.11)

Leaves Mbuti, Mota, Ust_Ishim, Kostenki14, MA1, WHG, EHG, Natufian and
Iran_N, on AADR's 1240K release (Mota is not in the Human Origins one);
110k SNPs with data in all nine (five are single low-coverage
individuals). The topology and its admixture weights were read from the
figure, an image, by eye. popmix's fit (score 35.96 on 8 degrees of
freedom) is admixtools2's to the digit. It has no f3 residual past |z| 2.14;
the paper reports no outlier past 3.

| Admixture edge | Published (read from the figure) | popmix | admixtools2 |
|---|---:|---:|---:|
| n1n3 → n1n4 | 0.47 | 0.355 | 0.355 |
| n1n2 → n1n4 | 0.53 | 0.645 | 0.645 |
| W → pY | 0.80 | 0.335 | 0.335 |
| YY → pY | 0.20 | 0.665 | 0.665 |
| basal_Eurasian → pIran_N | 0.62 | 0.706 | 0.706 |
| Y → pIran_N | 0.38 | 0.294 | 0.294 |

Natufian's and Iran_N's admixtures are near the figure's; EHG's (pY) is
its reverse. Either the figure's two labels at that node were read the wrong
way round, or the data moved it (WHG is one of three individuals here);
which of the two remains open.
