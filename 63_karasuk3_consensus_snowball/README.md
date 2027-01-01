# Study 63 — True-Diploid Consensus-Template Snowball from the Karasuk-3 Afanasievo Nuclear Family (`63_karasuk3_consensus_snowball`)

![Study 63 Summary](figures/study63_karasuk3_consensus_snowball.png)

## Main Findings

Scanning `2,744` Mendelian-phased `8 cM` consensus templates from the true-diploid Karasuk-3 Afanasievo nuclear family (`~2757–2529 BCE`, Khakassia) across all `11,503` historical genomes in the `32`-panel `genetic-networks` catalog recovers a sharply localized Steppe haplotype concentration—contrasting with the null observed in earlier imputed medieval Jewish → Roman tests. After filtering recurrent hotspots and pericentromeric windows (`> 5` continuous hits/window or `> 20 Mb` per `8 cM`), **`62 / 63` (`98.4%`)** individuals carrying `>= 2` clean rank-`<= 3` chromosomes ([outputs/arm_b_multichr_carriers.tsv](outputs/arm_b_multichr_carriers.tsv)) sit inside **`pontic_volga_steppe_ba` (`51`)**, **`central_europe_steppe_ba` (`6`)**, or **`xinjiang` (`5`)**, against **`1 / 9,791`** across the remaining `29` panels combined (one individual in Iron Age northwestern Europe). Strictly earlier (`< -2757 / -2700 CE`) multi-chromosome matches span Pontic–Volga, Lower Don, Kalmykia, Ukraine, and Hungarian Yamnaya burials across `2,700–4,900 km`, split onto paternal-only or maternal-only template reconstructions, and align earlier Yamnaya, intermediate Altai/Xinjiang Afanasievo, and Karasuk-3 across **`43` three-horizon phased loci (`41` unique windows)**—while two targeted follow-ups below bound how far individual parental copies can be traced into distant burials.

The [chromosome 2 family test](paternal_chr2/README.md) shows why two
father–son searches can return the same people. From 96 to 100 cM,
the father's two copies differed at only two of 1,471 called sites.
All 58 predictions that the mother added fell between 101 and 104 cM.
Two burials missed the peer criterion there and the third lacked
enough transversions. Both family controls fell below threshold,
leaving the three original matches as leads.

On chromosome 1 the [Asparn-Schletz comparison](asparn_schletz/README.md)
passed the family checks. The father resolved 128 maternal alleles
that the original search had left open. At the 111 positions observed
in the Austrian woman, she matched the predictions more often than
25 of 45 peers. The test required 36. The stronger second half also
had parallels among the peers, leaving the full match unconfirmed.

### True-diploid Mendelian phasing and the Karasuk-3 positive control

Unlike prior ancient consensus trials that relied on low-coverage imputed genomes across a few dozen loci, `AADR v66.p1` preserves native `0/1/2` diploid calls for a complete four-person nuclear family at Karasuk-3: father `I3950.DG` (`27.5×`), mother `I3388.DG` (`11.5×`), and two full sons `I3949.DG` (`27.1×`) and `I6714.DG` (`22.7×`). Autosomal call rates reach `92.4%–99.4%` with `14.1%–15.2%` native heterozygosity, `99.72%–99.77%` homozygote polarity concordance against their pseudo-haploid `.SG` replicates, and expected Mendelian opposite-homozygote rates (`0.11%–0.18%` father–son, `0.45%–0.47%` mother–son, `1.12%` full brothers, and `4.02%` between parents; [`outputs/karasuk3_diploid_qc.tsv`](outputs/karasuk3_diploid_qc.tsv)). Tiling `8 cM` windows (`4 cM` step) across all `22` autosomes partitions sibling transmission into `269` shared paternal (`PAT_BOTH`), `581` split paternal (`PAT_S1`/`S2`), `369` shared maternal (`MAT_BOTH`), and `481` split maternal (`MAT_S1`/`S2`) windows—`2,762` phased templates in total, of which `2,744` pass template QC ([`outputs/loci_and_run_summary.tsv`](outputs/loci_and_run_summary.tsv)).

Arm A tests those `2,744` templates against `53` unpaneled `>= 20k`-SNP Afanasievo burials from Russia (`45`), Xinjiang (`5`), and Mongolia (`3`) in `44.5 s`. Built-in positive control **`I3951.SG`** (Karasuk-3 paternal grandmother, `1st`-degree mother of `I3950.DG`) registers **`849` paternal (`PAT`) two-half hits versus `144` maternal (`MAT`) hits** (`5.9×` paternal specificity; median `full_z = 9.44` vs. `5.89`; [`outputs/arm_a_control_i3951.tsv`](outputs/arm_a_control_i3951.tsv)). Because `I3951.SG` shares `IBD1` across entire paternal chromosomes with `I3950.DG`, her same-chromosome outside-window OH rate drops alongside the inside-window rate (`median worst_oh_ratio_all = 1.037`), illustrating why the localized OH ratio targets distant founder segments rather than `1st`-degree relatives. Across the `52` non-control Afanasievo burials, `38` individuals carry `147` merged `continuous_all_carrier` tracts ([`outputs/arm_a_afanasievo_tracts.tsv`](outputs/arm_a_afanasievo_tracts.tsv)), led by euchromatic `20 cM` stretches in Mongolia (`SHT002.AG` at Shatar-Chuluu, `-3046 CE`, `chr11:4–24 cM` `PAT`; its separate `chr20:48–68 cM` spans overlap the Arm B hotspot noted below) and Xinjiang (`G218M5-2.SG` at Yili, `-2825 CE`, `chr5:0–20 cM` `PAT` and `chr7:112–132 cM` `MAT`), plus `12–16 cM` tracts in Altai (`I2069.SG` Kaminnaya Cave `-3111 CE`, `I11752.AG` Inskoy-Dol) and Khakassia (`I32497.TW`, `I6713.AG`).

### Sharp enrichment across the 32-panel catalog and Steppe–Chemurchek chronology

Running all `2,744` valid templates against Arm B (`11,503` profiles, using Steppe-matched reference allele frequencies from `813` `pontic_volga_steppe_ba` profiles) completed in `2m 06s` wall-clock across `6` parallel shards. That throughput reflects a `3.3×` single-thread optimization in `genetic-network-discovery/tools/experimental/scan_consensus.py` (commit `d0c1919`), which trimmed the chromosome-1 benchmark from `154.6 s` to `46.6 s` while keeping exact parity (`11,945` two-half hits, `37` continuous hits). Across `151,556` two-half hits genome-wide, `904` reach `continuous_all_carrier`.

Applying the euchromatic hotspot and physical-span gate (`<= 5` continuous hits per `(chrom, start_cm, end_cm, side)` window and `<= 20 Mb` per `8 cM` window) removes `316` hits across `32` windows—`27` hotspot windows led by `chr20:48–68 cM` (`10–32` hits/window on both parental sides) and `5` pericentromeric windows spanning `21.3–32.8 Mb` ([`outputs/arm_b_hotspot_audit.tsv`](outputs/arm_b_hotspot_audit.tsv))—retaining **`588` clean euchromatic hits** (`410` at rank `<= 3`, `236` at rank `#1` out of `~10,500` testable profiles; [`outputs/arm_b_continuous_hits.tsv`](outputs/arm_b_continuous_hits.tsv)). Clean hit density concentrates steeply in Steppe and Afanasievo-descended cohorts: **`418.2 / 1k`** in `pontic_volga_steppe_ba` (`189.4 / 1k` rank `#1`), **`169.9 / 1k`** in `xinjiang` (`71.9 / 1k` rank `#1`), and **`107.2 / 1k`** in `central_europe_steppe_ba` (`41.6 / 1k` rank `#1`), dropping sharply to `7.4 / 1k` (`0.8 / 1k` rank `#1`) in the `1,223`-profile `americas` negative control and `10.7 / 1k` across the remaining `22` smaller panels pooled ([`outputs/arm_b_panel_enrichment.tsv`](outputs/arm_b_panel_enrichment.tsv)).

Merging adjacent clean hits yields `500` tracts (`68` at `>= 12 cM`, up to `20.0 cM` in `KMM010.AG` at Komsomolec 1-Marfa; [`outputs/arm_b_merged_tracts.tsv`](outputs/arm_b_merged_tracts.tsv)). Among the **`227` strictly backward (`< -2757 / -2700 CE`) merged tracts**, `194 / 227` (`85.5%`) lie in `pontic_volga_steppe_ba`, `18` in `central_europe_steppe_ba`, `13` in `central_europe_neolithic_ca`, and `2` in `americas`. Filtering to individuals carrying `>= 2` distinct clean chromosomes at rank `<= 3` leaves **`63` multi-chromosome carriers** ([`outputs/arm_b_multichr_carriers.tsv`](outputs/arm_b_multichr_carriers.tsv)):
- **Earlier Pontic–Volga & Central European Yamnaya (`41` backward carriers across `pontic_volga_steppe_ba` and `central_europe_steppe_ba`):** Led by **`I32851.TW`** (Evdyk-1, Kalmykia `-2950 CE`, `5` chrs / `52 cM`, accompanied by cemetery-mates `I32871.TW` `4` chrs / `36 cM` and `I32868.TW` `3` chrs / `24 cM`), **`I24090.AG`** (Krivyansky-9, Lower Don `-2901 CE`, `4` chrs / `48 cM`, joined by `I24091.AG.TW` `3` chrs / `36 cM` plus `I26780.AG` and `I26782.AG`), **`I12168.AG.TW`** (Znamianka, Ukraine `-2966 CE`, `4` chrs / `48 cM`), **`I5126.SG`** (Nagyhegyes-Elep-Mikelapos, Hungarian Yamnaya `-2883 CE`, `~4,900 km` west, `4` chrs / `48 cM` across `6/6` rank `#1` tracts), and **`I6730.SG`** (Leschevo, Lower Volga `-2993 CE`, `4` chrs / `40 cM`, `4/4` rank `#1`). Pre-Yamnaya Eneolithic Steppe burials also surface at `2` chromosomes each (`VS5001.AG` Vinsady-5 `-3701 CE`, `20 cM` `PAT_only`; `I33307.TW` Volga-Chogray-Channel-53 `-3627 CE`, `24 cM`, `3/3` rank `#1`).
- **Template assignments:** `14` of the `63` carriers ranked only against paternal (`PAT`) chromosomes and `15` ranked only against maternal (`MAT`) chromosomes. At `>= 3` chromosomes, Krivyansky-9 `I24090.AG` (`4` chrs, `48 cM`, `4/4` rank `#1`) and Evdyk-1 `I32871.TW` (`4` chrs, `36 cM`) ranked only against templates from the father `I3950.DG`, whereas Balkin `I10567.AG` (`3` chrs, `36 cM`), Tsagan-Usn `I33308.TW` (`3` chrs, `32 cM`), and Temrta-4 `RISE548.TW` (`3` chrs, `28 cM`) ranked only against templates from the mother `I3388.DG`.
- **Later Chemurchek matches (`5` carriers in `xinjiang`) & lone non-Steppe hit:** All `5` Xinjiang multi-chromosome carriers belong to Bronze Age Chemurchek cemeteries (`C1703.AG.SG` Tuoganbai `3` chrs / `24 cM`, `C1707.AG` Bolati `2` chrs / `28 cM`, `C2048.AG` Chaganguole `2` chrs / `28 cM`, `C3344.AG` Songshugou `2` chrs / `20 cM`, `C2037.AG.SG` Chaganguole `2` chrs / `16 cM`), matching documented Afanasievo-related ancestry in northern Xinjiang. Across the other `29` panels (`9,791` profiles), only one individual (`CGG_2_022443.SG`, Iron Age France `-505 CE`, `2` `8 cM` `MAT` tracts) clears the `>= 2`-chromosome rank-`<= 3` gate.

### Template matches in three periods and interpretive boundaries

Intersecting Arm A's non-control Afanasievo continuous hits with Arm B's clean earlier Steppe (`direction = backward`, rank `<= 3`) hits on the exact same Mendelian-phased template recovers **`43` three-horizon phased loci (`41` unique windows across `14` autosomes; [`outputs/three_horizon_loci.tsv`](outputs/three_horizon_loci.tsv))**. Examples include `chr4:60–68 cM` (`K3_PAT_S2`: Evdyk-1 `I32851.TW` `-2950 CE` r1 + Kiziliskiy `I7483.SG` r2 + Kaminnaya Cave `I2069.SG` `-3111 CE` + Karasuk-3 `I3954.SG` + Karasuk-3 `.DG`), `chr11:100–112 cM` (`K3_PAT_S1`: Evdyk-1 `I32871.TW` `-2912 CE` r1 + Kaminnaya Cave `I2069.SG` + Afanasieva Gora `I20559.AG` + Karasuk-3), `chr5:56–68 cM` (`K3_PAT_BOTH`: Mokro-Chaltyrsky-1 `I24093.AG` + Krivyansky-9 `I26778.AG` + Kamyshta-1 `I32501.TW` + Choburak-1 `I25159.AG` + Karasuk-3), and `chr16:108–120 cM` (`K3_MAT_S2`: Podlesny-1 `I1450.AG` `-3203 CE` + Lopatino `I0443.AG` + Kutuluk `I0444.AG` + Orlovka `I6297.AG.TW` + Kamyshta-2 `I32497.TW` + Afanasieva Gora `I6713.AG` + Karasuk-3).

These findings clarify both the reach and limits of earlier-to-even-earlier consensus-template scanning: native un-imputed diploid phasing, a rapid founder horizon separating `~3000 BCE` Pontic–Volga Yamnaya from `~2750–2530 BCE` Khakassia Afanasievo, and dense source-era sampling recover a strong Steppe-wide geographic signal. Because shared founder ancestry across that horizon generates widespread `8–16 cM` shared blocks—and because sparse distant observations alongside the [chromosome 2](paternal_chr2/README.md) and [Asparn-Schletz](asparn_schletz/README.md) family checks leave multiple parental copies compatible with individual distant burials—template labels record which parent supplied the Karasuk-3 reconstruction rather than resolving specific household transmission routes or exact generation counts pending targeted diploid (`GLIMPSE2`/`ancIBD`/raw-BAM) verification.

---

## 1. Panel Enrichment Summary (Arm B, `11,503` Profiles)

Complete 46-row breakdown (all `32` main panels plus shared `jewish` overlap slices): [`outputs/arm_b_panel_enrichment.tsv`](outputs/arm_b_panel_enrichment.tsv).

| Panel | Profiles | Clean Hits (`/1k`) | Rank `<= 3` | Rank `#1` (`/1k`) | Backward Tracts | Multi-Chr (`>= 2` chrs, `rk <= 3`) |
|---|---:|---:|---:|---:|---:|---:|
| **`pontic_volga_steppe_ba`** | **813** | **340 (`418.2`)** | **255** | **154 (`189.4`)** | **194** | **51** |
| **`xinjiang`** | **153** | **26 (`169.9`)** | **19** | **11 (`71.9`)** | **0** | **5** |
| **`central_europe_steppe_ba`** | **746** | **80 (`107.2`)** | **58** | **31 (`41.6`)** | **18** | **6** |
| `iron_age_nw_europe` | 1,132 | 36 (`31.8`) | 29 | 13 (`11.5`) | 0 | 1 |
| `medieval_nw_europe` | 861 | 22 (`25.6`) | 9 | 5 (`5.8`) | 0 | 0 |
| `central_europe_neolithic_ca` | 704 | 14 (`19.9`) | 9 | 7 (`9.9`) | 13 | 0 |
| `slavic_period` | 492 | 6 (`12.2`) | 3 | 3 (`6.1`) | 0 | 0 |
| `viking_scandinavia` | 575 | 6 (`10.4`) | 4 | 0 (`0.0`) | 0 | 0 |
| `carpathian_migration` | 1,523 | 14 (`9.2`) | 5 | 2 (`1.3`) | 0 | 0 |
| `americas` (negative control) | 1,223 | 9 (`7.4`) | 2 | 1 (`0.8`) | 2 | 0 |
| All other `22` panels pooled | 3,281 | 35 (`10.7`) | 17 | 9 (`2.7`) | 0 | 0 |
| **Total (`32` panels)** | **11,503** | **588 (`51.1`)** | **410** | **236 (`20.5`)** | **227** | **63** |

---

## 2. Leading Multi-Chromosome Carriers (`>= 2` Clean Chromosomes, Rank `<= 3`)

Complete `63`-individual roster: [`outputs/arm_b_multichr_carriers.tsv`](outputs/arm_b_multichr_carriers.tsv).

| Target ID | Panel | Site (Country) | Mean Date | Chrs (Total cM) | Side Split | Clean Rank-`<= 3` Tracts |
|---|---|---|---:|---:|:---:|---|
| `I32851.TW` | `pontic_volga_steppe_ba` | Evdyk-1 (Russia) | `-2950 CE` | `5` (`52.0 cM`) | `both` (`4P/2M`) | `c4P(12,r1), c6M(8,r1), c7P(8,r3), c7M(8,r1), c11P(8,r3), c18P(8,r2)` |
| `I5126.SG` | `central_europe_steppe_ba` | Nagyhegyes (Hungary) | `-2883 CE` | `4` (`48.0 cM`) | `both` (`1P/3M`) | `c2M(8,r1), c3M(8+8,r1), c4M(8+8,r1), c8P(8,r1)` (`6/6` r1) |
| `I12168.AG.TW` | `pontic_volga_steppe_ba` | Znamianka (Ukraine) | `-2966 CE` | `4` (`48.0 cM`) | `both` (`3P/2M`) | `c1M(8,r1), c2P(12,r1), c11P(8,r1), c14M(12,r1), c14P(8,r2)` |
| `I24090.AG` | `pontic_volga_steppe_ba` | Krivyansky-9 (Russia) | `-2901 CE` | `4` (`48.0 cM`) | **`PAT_only`** | `c1P(8,r1), c2P(8,r1), c6P(16,r1), c15P(16,r1)` (`4/4` r1) |
| `I6730.SG` | `pontic_volga_steppe_ba` | Leschevo (Russia) | `-2993 CE` | `4` (`40.0 cM`) | `both` (`3P/1M`) | `c2P(8,r1), c4P(12,r1), c9P(12,r1), c11M(8,r1)` (`4/4` r1) |
| `RISE240.TW` | `pontic_volga_steppe_ba` | Sukhaya-Termista-1 (Russia) | `-2755 CE` | `4` (`40.0 cM`) | `both` (`3P/1M`) | `c5P(8,r1), c7P(8,r1), c12P(12,r1), c17M(12,r1)` (`4/4` r1) |
| `I32871.TW` | `pontic_volga_steppe_ba` | Evdyk-1 (Russia) | `-2912 CE` | `4` (`36.0 cM`) | **`PAT_only`** | `c1P(8,r2), c6P(8,r1), c11P(12,r1), c19P(8,r1)` |
| `I24091.AG.TW` | `pontic_volga_steppe_ba` | Krivyansky-9 (Russia) | `-2941 CE` | `3` (`36.0 cM`) | `both` (`2P/1M`) | `c2P(16,r1), c7M(12,r1), c19P(8,r1)` (`3/3` r1) |
| `I10567.AG` | `pontic_volga_steppe_ba` | Balkin (Russia) | `-2765 CE` | `3` (`36.0 cM`) | **`MAT_only`** | `c3M(16,r1), c8M(8,r3), c19M(12,r1)` |
| `I33308.TW` | `pontic_volga_steppe_ba` | Tsagan-Usn (Russia) | `-2790 CE` | `3` (`32.0 cM`) | **`MAT_only`** | `c4M(8+8,r1), c8M(8,r3), c21M(8,r1)` |
| `C1703.AG.SG` | `xinjiang` | Tuoganbai (China) | `-2250 CE` | `3` (`24.0 cM`) | `both` (`2P/1M`) | `c8M(8,r1), c12P(8,r1), c14P(8,r3)` |
| `C1707.AG` | `xinjiang` | Bolati (China) | `-2682 CE` | `2` (`28.0 cM`) | **`MAT_only`** | `c2M(16,r2), c7M(12,r1)` |
| `C2048.AG` | `xinjiang` | Chaganguole (China) | `-2275 CE` | `2` (`28.0 cM`) | `both` (`1P/1M`) | `c2P(12,r2), c3M(16,r1)` |
| `I33307.TW` | `pontic_volga_steppe_ba` | Volga-Chogray-53 (Russia) | `-3627 CE` | `2` (`24.0 cM`) | `both` (`1P/1M`) | `c4M(8+8,r1), c13P(8,r1)` (`3/3` r1) |
| `VS5001.AG` | `pontic_volga_steppe_ba` | Vinsady-5 (Russia) | `-3701 CE` | `2` (`20.0 cM`) | **`PAT_only`** | `c13P(8,r2), c15P(12,r1)` |

---

## 3. Reproducibility & Verification

Run the standalone offline verification suite (zero network access, zero private paths):

```bash
python3 -B 63_karasuk3_consensus_snowball/verify.py
```

Key files:
- [`DESIGN.md`](DESIGN.md) — Pre-registered seed-family QC, Mendelian phasing rules, two-arm protocol, hotspot gates, and interpretive boundaries.
- [`outputs/inputs.tsv`](outputs/inputs.tsv) — Sizes and SHA-256 digests for all public `AADR v66.p1`, `32`-panel bundle, derived locus, and `scan_consensus.py` inputs.
- [`prepare_karasuk3.py`](prepare_karasuk3.py) — Streams Karasuk-3 `.DG` / `.SG` replicates and `53` unpaneled Afanasievo profiles from `AADR v66.p1` `2M.geno.zst` and writes [`outputs/karasuk3_diploid_qc.tsv`](outputs/karasuk3_diploid_qc.tsv).
- [`build_loci.py`](build_loci.py) — Tiles Mendelian-phased `8 cM` (`4 cM` step) consensus templates across autosomes `1–22` and builds the dated `32`-panel target metadata wrapper.
- [`analyze_results.py`](analyze_results.py) — Merges Arm A and `6`-shard Arm B outputs, executes hotspot and physical-span filtering, and emits all compact summary TSVs under `outputs/`.
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study63_karasuk3_consensus_snowball.png`](figures/study63_karasuk3_consensus_snowball.png) and [`.pdf`](figures/study63_karasuk3_consensus_snowball.pdf).
- [`verify.py`](verify.py) — Standalone offline regression, provenance, QC, and privacy verifier.
