# Study 51 — Poseidon Steppe–Danube–Wielbark Ingestion, `pack_panel.py` Stress Test, and Cross-Archive Kinship Discovery (`DESIGN.md`)

## 1. Objective & Scope

This study tests Discovery's experimental PLINK/EIGENSTRAT packer (`genetic-network-discovery/tools/experimental/pack_panel.py`, commit `d7aa67b`) on three newly published, non-`AADR v66.p1` Poseidon `1240K` cohorts spanning the Iron Age and Migration-era Steppe–Danube–Wielbark corridor, screens all `238` scorable focal individuals within-cohort, across-cohort, and against the entire `24`-panel `genetic-networks` collection (`AADR v66.p1` `2M` profiles plus overlapping cemetery AADR anchors), and subjects every cross-archive, cross-site, and unannotated trigger to full Stage-2 pseudo-haploid validation.

### Focal Poseidon Datasets (`238` scorable focal profiles; `1` ultra-low-coverage exclusion)

1. **`2025_Schuetz_Sarmatians`** (`minotaur-archive v0.2.7`, `schuetz_sarmatians.zip` SHA-256 `7e06084e5c2f8902c8f564cb13bf38ccd9a5883be5fa0f1ab00ec5a1f8f7c881`, `Schütz et al. Cell 2025`, `doi:10.1016/j.cell.2025.05.009`):
   - `156` focal primary profiles (`139` Hungary, `17` Romania; `100%` `Shotgun`, `UDG = half`, `min = 185,157` / median `860,867` SNPs; `0` excluded).
   - Metadata backfilled deterministically from published supplementary workbooks `schuetz_mmc2.xlsx` (`Table_S1a`, `Table_S1c`, `Table_S1d`) and `schuetz_mmc7.xlsx` (`Table_S6a`): calibrated radiocarbon dates (`68` profiles) plus archaeological context bounds (`88` profiles, including Pre-Sarmatian Iron Age `LMO-8` and `RAM-7` at `801–420 calBCE`), `Grave no.` skeletal codes, `Yleaf` + `YFull` Y haplogroups (`77/77` males), `Schmutzi`/`HaploGrep` mtDNA (`156/156`), and published `correctKin` (`36` rows) / `ancIBD` (`2,070` rows) control sets.
   - Contamination audit: `ANGSD` X-chromosome contamination on males (`n = 77`) has median `0.0083`, with `3` males slightly above `0.05` (`MDH-405_MNT` `0.0885`, `PLG-4_MNT` `0.0555`, `MDH-462_MNT` `0.0550`, carried as explicit review warnings; female `ANGSD ~ 0.26` reflects diploid XX heterozygosity, so female QC uses `Schmutzi` mtDNA contamination from `Table_S1a`).
2. **`2026_Ghalichi_IAEliteNomads`** (`community-archive v1.0.1`, `ghalichi_nomads.zip` SHA-256 `a49443b449c26e043d12df169383e3a484473f2133ffdbdddb545041b40b4add`, `Ghalichi et al. Sci Adv 2026`, `doi:10.1126/sciadv.aef0108`, `PRJEB108948`):
   - `45` scorable focal primary profiles (`>= 20,000` SNPs; `BIR009` excluded at `192` SNPs) across `12` Kazakhstan Iron Age sites (`959–250 BCE`, incl. Eleke Sazy `11`, Birlik `8`, Shilikty `6`, Bakybulak `4`, Serekty `4`, Berel `3`, Akbeit I `2`, Koktubek `3`, Nurken `2`, Issyk Golden Man `GOM001` `22,082` SNPs, Urdzhar `URD002` `25,606` SNPs).
   - `25` `UDG = half` and `20` `UDG = minus` libraries: **strict transversion gating (`Z_tv`, 4-way TV pHMM, `6`-class substitution balance) is mandatory** for every pair involving a `UDG = minus` individual.
3. **`2026_Golubinski_Maslomecz`** (`community-archive v1.0.2`, `golubinski_maslomecz.zip` SHA-256 `1abd20c8a7fb5f1894f8030f3ecc4326ae8c694f2dad193780f8d4e8b2e01f76`, `Golubiński et al. Genome Biol 2026`, `doi:10.1186/s13059-026-03969-4`, `PMC12924530`):
   - `37` focal primary profiles (`min = 242,882` / median `678,950` SNPs, `26` `UDG = mixed` + `11` `UDG = plus`, `175–350 CE`) across `5` Wielbark sites in eastern Poland (`Masłomęcz` `27`, `Gródek` `7`, `Strzyzów` `1`, `Moroczyn` `1`, `Werbkowice Kotorów` `1`).
   - `PL048` (`Schmutzi = 0.08`) and provisional mtDNA labels `H2a5 (?)` / `V (?)` carried as explicit conservative flags.

## 2. Harmonization & Polarity Verification (`pack_panel.py`)

All three PLINK packages are harmonized via `tools/experimental/pack_panel.py --plink <prefix> --target-snp v66.p1_2M_compatibility.aadr.patch.PUB.snp --het-policy reject` onto the exact `AADR v66.p1` `2M_compatibility` grid (`1,243,531` SNPs, `snp_sha256 = 8ded7425...`):
- `schuetz`: `711,580` `matched_direct`, `0` polarity flips, `0` allele mismatches, `0` heterozygotes.
- `ghalichi`: `711,580` `matched_direct`, `0` polarity flips, `0` allele mismatches, `0` heterozygotes.
- `golubinski`: `700,585` `matched_direct`, `0` polarity flips, `0` allele mismatches, `0` heterozygotes.
- Empirical cross-archive polarity verification on the known Masłomęcz duplicate (`PCA0113.SG` in `AADR` `2M.geno.zst` × `PL085` in `packed_golubinski`): `ov = 15,151`, `p0 = 0.10758` (`0.495×` unrelated `0.21743`; flipped = `0.89242`), confirming exact A1/A2 alignment with zero strand inversion.

## 3. Pre-Registered Positive Controls & Duplicate-Skeleton Controls

1. **Cross-archive duplicate-skeleton control:** `PL085` (`Golubiński 2026`, petrous) × `PCA0113.SG` (`Stolarek 2023` in `AADR v66.p1`, tooth), Masłomęcz Grave 260 (`PMC12924530`).
2. **Cross-archive biological kinship controls:**
   - `PL076` (`Golubiński 2026`) × `PCA0105.SG` (`Stolarek 2023`, `AADR v66.p1`): 1st-degree/half-sibling pair missed by `ancIBD` due to low `PCA0105` coverage (`PMC12924530`).
   - `Schütz Cell 2025` `Table_S1d`/`Table_S6a` cross-publication bridges into our `24`-panel registry: `OFU-168_MNT × TMH-509.SG` (`506 cM`), `OFU-422_MNT × TMH-199.SG` (`342 cM`), `OFU-168_MNT × TMH-798.SG` (`259 cM`), `OFU-422_MNT × SZOD1-829.SG` (`123 cM`), `POG-10_MNT × chy001.SG` (`56 cM`), `MDH-209_MNT × R10658.SG` (`35 cM`), `MDH-82_MNT × R6759.SG` (`31 cM`), `POG-10_MNT / RLS-1_MNT / FKD-150_MNT × DA139.SG` (`29–30 cM`).
3. **Within-cohort controls:** `Schütz Table_S1d` (`correctKin` within-156 pairs) and `Table_S6a` (`>= 12 cM`); `Ghalichi` `.janno` (`BIR002 × SHI002`, `BIR012 × SHI002`, `ESZ011 × ESZ012`); `Golubiński` `ancIBD` (`PL067 × PL083`, `PL062 × PL063`, `PL060 × PL063`, `PL054 × PL060`).

## 4. Three-Part Screening, Validation & Novelty Protocol

1. **Part A — Global Cross-Archive Duplicate Guard, Stage-1 SVD Sweep & Uniparental Sweep:**
   - Merge all `238` focal Poseidon profiles with all `AADR v66.p1` `2M` profiles from the `24`-panel `genetic-networks` release (`7,324` regional + Jewish AADR profiles) plus any additional `AADR v66.p1` `Pass` burials at overlapping cemeteries (`PCA0105.SG`, `PCA0113.SG`, etc., not already owned by a panel).
   - Run exact `22`-autosome duplicate-skeleton audit (`max_ratio <= 0.65`, or `autosomes == 22 & median <= 0.58 & n_le65 >= 20`) on all `238 × (238 + N_aadr)` pairs (reporting any cross-archive or within-Poseidon duplicates as `hold`).
   - Run single-pass BLAS `22`-chromosome GEMM + 3-fold out-of-fold rank-`25` SVD mismatch calibration (`z_all`, `z_tv`, MAD-scaled) on all `238 × (238 + N_aadr)` pairs (`min_ov >= 20,000` all SNPs, `min_tv >= 4,000` TVs; plus relaxed `>= 10,000` overlap audit on `GOM001`/`URD002`/`PCA0105`/`PCA0113`). Trigger thresholds: primary `r <= 0.96, z >= 5.0, z_tv >= 2.5`; relaxed contemporary (`date_gap <= 180 yr`) `r <= 0.97, z >= 4.0, z_tv >= 2.0` (and transversion-only `r_tv <= 0.955, z_tv >= 4.0` for `UDG = minus` pairs).
   - Enumerate cross-archive uniparental (`Y` + `mt`) exact and nested branch matches (`<= 180 yr` birth gap) against all `7,869` `genetic-networks` profiles.
2. **Part B — Two Dedicated `Adaptive Kinship` Regional Screens (`20`-Seed Forward/Reverse Stability + `window_audit`):**
   - **Screen 51A (`sarmatian_wielbark`):** `193` focal (`156` Schütz + `37` Golubiński) + contemporary European/Danube/Sarmatian `AADR v66.p1` seam anchors (`Madaras-Halmok`, `Masłomęcz` incl. `PCA0105/PCA0113`, `Szeged`/`Kiskundorozsma`, `TMH`/`SZOD1`, `R10658`, `R6759`, `DA139`, `chy001`, plus Carpathian/NW-Europe/Balkans/Steppe anchors).
   - **Screen 51B (`kazakh_elite_nomads`):** `45` focal (`Ghalichi`) + all `596` `iron_age_kazakhstan`, `steppe_altai`, `xinjiang`, and `xiongnu_mongolia` Steppe anchors (`641` total).
3. **Part C — Deep Stage-2 Pseudo-Haploid Validation & Strict Novelty Triage:**
   - Every non-duplicate cross-archive trigger, cross-site (`>= 10 km`) trigger, and unannotated within-cohort trigger undergoes nearest-`30` unrelated high-coverage non-minus SVD peer selection, ungated `4`-way (`fwd/rev × all/tv`) pHMM, `pedigree_model` (`all_c10`, `tv_c6`), `genetic_kinship` pairwise degree ladders + `152`-history unordered trios (for `>= 3`-person clusters), `15`-peer (`135`-interval) segment null tests, `6`-class substitution balance (`UDG = minus` mandatory gate), and `22`-chromosome LOCO jackknifes.
   - No cross-site or cross-archive hit is labeled novel until verified absent from (1) duplicate-skeleton holds, (2) `Schütz Table_S1d`/`Table_S6a`, (3) `Ghalichi` `.janno` & published kinship tables, (4) `Golubiński` `PMC12924530`, and (5) `AADR` `Family relations`.
