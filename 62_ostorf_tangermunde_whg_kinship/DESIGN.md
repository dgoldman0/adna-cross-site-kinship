# Study 62 — Deep Genomic Investigation of the Ostorf–Tangermünde Late Neolithic Forager-Ancestry Kinship Bridge (`62_ostorf_tangermunde_whg_kinship`)

## 1. Scientific Questions & Pre-Registered Hypotheses

Study 61 (`61_network_sweep_32panel`) surfaced an unannotated cross-publication, cross-site Late Neolithic biological kinship link spanning `125.2 km` across the north German plain between **`OST003.AG`** (*Ostorf*, Mecklenburg-Vorpommern; `M`, `3364–3102 calBCE`, *Posth et al. Nature 2023*, `PRJEB51862`) and **`TGM009.AG`** (*Tangermünde*, Saxony-Anhalt; `M`, `3483–3104 calBCE`, *Rivollat et al. Sci Adv 2020*, `PRJEB36208`), with three-person pseudo-haploid `Genetic Kinship` placing `OST003.AG` between same-site kinsman **`OST002.AG`** and `TGM009.AG`.

Pseudo-haploid 1240K screening leaves five substantive biological questions open, each addressed here through paired on-disk `AADR v66.p1` screening (Module A) and raw-BAM Stage-3 diploid validation (Module B):

1. **Ancestry origin of the shared IBD haplotypes (`WHG` vs. `EEF`):** Both Ostorf and Tangermünde carry admixed Western Hunter-Gatherer (WHG) and Early European Farmer (EEF / Anatolian Neolithic) ancestry (`OST003` carries `Y = I-L121 [I1]` and `mt = J1c3j`; `TGM009` carries `Y = I-S6595 [I2a2a1b1]` and coarse `mt = JT`; `OST002` carries `Y = I-S6635 [I2a2a]` and `mt = H`). We pre-register genome-wide and tract-resolved local-ancestry decomposition (all-SNP and transversion-only `f4`-ratio plus per-SNP and phased-haplotype WHG-vs-EEF log-likelihood ratios) to test whether the shared Ostorf–Tangermünde segments descend from surviving hunter-gatherer lineages, regional farmer intermarriage (`TRB / Elb-Havel`), or both.
2. **Exact diploid IBD, pedigree degree, and transitive three-way structure (`OST002–OST003–TGM009`):** All three men sit at `687k–780k` 1240K SNPs. Diploid `GLIMPSE2` phasing + `ancIBD` (`>= 4 / 8 / 12 cM`, `>= 220` SNPs/cM) + phase-free `GP`-Cotterman uHMM + imputation-free raw-BAM `IBS0` / `R_tv` + diploid Mendelian gene-dropping degree posteriors resolve exact shared centimorgans, test whether `OST002 × TGM009` shares shorter diploid tracts through `OST003`, and distinguish same-side vs. two-sided transmission.
3. **Maternal vs. paternal path (`chrX` hemizygous IBD + `HaploGrep 3` MT re-calling + Y audit):** Because `OST002`, `OST003`, `TGM009`, and `TGM008` are males, raw-BAM `chrX` reads are naturally hemizygous (phased without imputation) and directly test female-mediated kinship paths. Re-calling `TGM009`'s mitochondrial genome from its public BAM tests whether coarse `mt = JT` resolves to `J1c3j` (matching `OST003`) or a distinct clade, and dedicated capture BAMs test whether `OST001`'s missing mtDNA can be recovered.
4. **Enclave inbreeding (`hapROH`) and wider regional/Baltic reach:** Official imputation-free `hapROH` on both `AADR` 1240K genotypes and raw BAM pileups (cross-checked against diploid `GP-ROH`) measures whether small-enclave bottlenecks contribute to background IBD. Simultaneously, Module A audits overlooked same-site burials (`OST001.AG` `161k` SNPs, `TGM008.AG` `14k` SNPs) and sweeps all **`202` unscreened public Scandinavian Neolithic genomes (`4500–2500 BCE`, Denmark/Sweden/Norway)** plus German WHG-rich Neolithic burials (`Blätterhöhle`, `Weyhe-Dreye`) for any additional northern European / Baltic connections.
5. **Chronology & Freshwater Reservoir Effect (FRE):** Ostorf burials are documented to carry heavy freshwater fish diets capable of shifting bone collagen radiocarbon ages `200–500` years older (*Lübke et al. 2009*; *Fernandes et al. 2015*). Published `δ13C / δ15N` offsets are reviewed alongside the genetic chronology.

---

## 2. Pre-Registered Target Roster, Provenance Anomaly & Controls

| Sample | Genetic ID | Site (`km` from Ostorf) | Role | Sex | 1240K SNPs | UDG | Nuclear ENA Run (`AWS S3` MB) | MT Capture Run |
|---|---|---|---|:---:|---:|---|---|---|
| `OST003` | `OST003.AG` | Ostorf (`0`) | Focal bridge hub | M | `691,009` | `ds.half` | `ERR10693237` (`66.6`) | `ERR10693381` |
| `TGM009` | `TGM009.AG` | Tangermünde (`125.2`) | Focal bridge endpoint | M | `687,442` | `ds.half` | `ERR3813826` (`57.0`) | *(in nuclear BAM)* |
| `OST002` | `OST002.AG` | Ostorf (`0`) | Same-site kinsman | M | `780,226` | `ss.minus` | `ERR10693165` (`168.5`)* | `ERR10693380` |
| `OST001` | `OST001.AG` | Ostorf (`0`) | Earlier same-site burial | F | `160,969` | `ds.half` | `ERR10693235` (`12.2`) | `ERR10693379` |
| `TGM008` | `TGM008.AG` | Tangermünde (`125.2`) | Low-cov same-site burial | M | `14,165` | `ds.half` | `ERR3813825` (`1.3`, raw pileup/MT only) | *(in nuclear BAM)* |
| `I1565` | `I1565.AG` | Blätterhöhle (`335`) | WHG-rich LN negative control | M | `855,989` | `ds.half` | `ERR2181094` (`142.5`) | `ERR2181231` |
| `DRI001` | `DRI001.AG` | Drigge, Rügen (`145`) | Mesolithic Mecklenburg negative control | M | `796,532` | `ds.half` | `ERR10693149` (`142.0`) | `ERR10693329` |

\* **ENA `PRJEB51862` metadata swap guard:** ENA lists `ERR10693165` (`OST002.C0201.bam`, `727 MB` ENA / `168.5 MB` AWS SRA) under `sample_alias = GFW009`, and `ERR10693236` (`GFW009.A0101.bam`, `22 MB`) under `sample_alias = OST002`. Module B explicitly retrieves `ERR10693165` for `OST002` and enforces `>= 99%` raw transversion concordance against `OST002.AG` in `AADR v66.p1` (and `< 75%` against `GFW009.AG`) as a hard fail-closed identity gate.

---

## 3. Quality Gates & Calibration Rules

- **Strict AADR concordance:** Every imputed `GP >= 0.99` homozygote call and raw BAM pileup call must match `AADR v66.p1` at `>= 99.0%` on transversions (`>= 98.0%` for `ss.minus` `OST002` after `7 bp` terminal base-quality masking).
- **Coverage & negative-control floor:** `GLIMPSE2` diploid `ancIBD` runs on the `6` `>= 100k`-SNP genomes (`OST003`, `TGM009`, `OST002`, `OST001`, `I1565`, `DRI001`); `OST001` (`161k` SNPs) is audited against `chr3_GP99 >= 0.70` and flagged if below floor; `TGM008` (`14k` SNPs) is never imputed and is tested strictly via imputation-free raw-BAM pileup against `GP >= 0.99` phased panels + MT/Y checks. Negative-control pairs involving `I1565` and `DRI001` empirically calibrate background WHG-rich `ancIBD` rates (`>= 4 / 8 / 12 cM`).
- **Imputation-free verification:** Every reported diploid `ancIBD >= 8 cM` tract must be verified by BOTH `GP >= 0.99` `IBS0` and imputation-free raw-BAM (`>= 2×` and `>= 1×` TV) mismatch depression inside vs. outside the tract.
- **No private paths or personal genomes** in any committed file; all paths are supplied via CLI arguments.
