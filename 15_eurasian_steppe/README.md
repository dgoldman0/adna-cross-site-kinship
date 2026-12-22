# Study 15 — Eurasian Steppe (`15_eurasian_steppe`)

**Bottom line.** Extending the full modernized kinship toolkit (`22`-autosome identity audit, `03_adaptive_kinship` cross-fitted screen with 20-seed stability, a scheduling replay and three sensitivity fits per region, scoped distant-kinship review with four-way pHMM and 6-class substitution audits, `Genetic Kinship 0.2.1` unordered 152-history trios, and nearest-ancestry reference matching) to two independent Eurasian Steppe networks in public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`) recovered **`24` of `24`** archive-annotated internal pair records (`10/10` in Xiongnu Mongolia, `14/14` in Iron Age Kazakhstan), flagged a **possible cross-study duplicate** (`MJ-51 × TAL003` at `Taldy-2`), independently replicated a **348 km cross-site elite Xiongnu pair** (`ATS001 × DA39`) without imputation, and surfaced **five additional unannotated kinship leads** across both regions—including a **160.5 km cross-border Kazakhstan–Russia Sarmatian pair** (`BSB002 × MJ-56`) and a **four-chromosome distant-kinship pair** (`SGZ001 × SGZ002`) already sitting unlinked in the comparison release.


The ordinary screen used 20 priority draws per pair. The columns ending in `_rev` replay those draws with reversed pair scheduling. The separate four-way audits select markers from both chromosome ends and compare all markers with transversions. The two Taldy-2 records involving DA13 may represent one biological relationship, so the 24 control records may include a repeat.

In [Study 29](../29_regional_followup/README.md) every previously stable pair in the two main fits retained a common 12-centimorgan window when marker selection began at either end of the chromosome. The Segizsay pair also shared 97.73 centimorgans on four chromosomes across the Kazakhstan fit and an earlier comparison panel under the same method. The two fits use the same people.

The frozen [registry calendar](outputs/registry_dates.tsv) preserves reviewed birth intervals and explicit burial ranges. For DEL001 and KRY001 the possible birth years are at least 244 years apart. The older mean-based estimate of 178 years admitted this mitochondrial label match to the 180-year list.

---

## Substudies

| Substudy | Window (`n` focal / sites) | Controls (`main`) | Identity holds | Key findings beyond AADR `v66.p1` annotations | Report |
|---|---|---:|---:|---|---|
| **15A — Xiongnu Mongolia** | `1700–2300 BP` or `"xiongnu"` (`77` / `38`) | `10/10` (`10/10` repro) | `0` | Unrecorded 6th cross-site edge `AST001 × SKT009` (`13.6 km`); Grave #48 cross-study `CHN016 × I6232` (`Y = Q-Y145452`); non-imputed `348 km` replication `ATS001 × DA39` (*Gnecchi-Ruscone et al. 2025*); `Ulaangom` distant lead `I6356 × I7022` (`21.9 cM` 4-way); undated `Ulaanzuukh` stratification traps (`ULN006/007/010`) rejected by 4-way pHMM + nearest-ancestry audit | [`xiongnu_mongolia/README.md`](xiongnu_mongolia/README.md) |
| **15B — Iron Age Kazakhstan** | `1750–2950 BP` (`86` / `45`) | `14/14` (`14/14` repro) | `1` (`MJ-51 × TAL003`) | Possible cross-study `Taldy-2` duplicate `MJ-51 × TAL003` (`id = 0.445–0.593`); `160.5 km` cross-border `Bisoba × Perevolochan-2` Sarmatian lead `BSB002 × MJ-56` (`mt = U5b2c`, `84.3 cM` 4-way); `Segizsay` distant lead `SGZ001 × SGZ002` (`90.3 cM` across 4 chr, `22/22` LOCO, already in the comparison release); low-overlap `KBU002 × KBU003` (`mt = I4a`); unique hub `BRE009` in `Berel` trio and `AKB001` in cross-site Tasmola trios | [`iron_age_kazakhstan/README.md`](iron_age_kazakhstan/README.md) |

---

## Summary Across All Six Fits

Full table: [`outputs/summary.tsv`](outputs/summary.tsv).

| Substudy | Fit | People (`focal`) | Focal triggered | Focal reproducible | Cross-site triggers | Focal controls (`repro`) |
|---|---|---:|---:|---:|---:|---:|
| `xiongnu_mongolia` | `main` | 77 (`77`) | 12 | 12 | 3 | 10/10 (`10`) |
| `xiongnu_mongolia` | `wider` | 109 (`77`) | 12 | 12 | 3 | 10/10 (`10`) |
| `xiongnu_mongolia` | `external` | 100 (`77`) | 12 | 11 | 3 | 10/10 (`9`) |
| `iron_age_kazakhstan` | `main` | 86 (`86`) | 15 | 14 | 3 | 14/14 (`14`) |
| `iron_age_kazakhstan` | `core_800_300` | 63 (`63`) | 14 | 11 | 4 | 11/12 (`11`) |
| `iron_age_kazakhstan` | `external` | 169 (`86`) | 15 | 14 | 3 | 14/14 (`14`) |

---

## Targeted Nearest-Ancestry Audit (Stratification vs. Localized IBD)

Full tables: [`outputs/targeted_audits.tsv`](outputs/targeted_audits.tsv) and [`outputs/targeted_audit_substitutions.tsv`](outputs/targeted_audit_substitutions.tsv).

Evaluating every unrecorded ordinary, boundary, and distant-kinship lead against both the regional outside bank and the **30 closest-ancestry outside peers** (`nearest_ancestry_30`, chosen by mean genome-wide transversion mismatch) separates localized shared segments from background ancestry stratification:

- **Surviving localized IBD (zero genome-wide inflation or strong 4-way drop on matched references):** `AST001 × SKT009`, `CHN016 × I6232`, `ATS001 × DA39` (`348 km`), `I6356 × I7022`, `BSB002 × MJ-56` (`160.5 km`), and `SGZ001 × SGZ002` (four chromosomes).
- **Low-overlap genome-level lead (insufficient marker density for 12 cM localization):** `KBU002 × KBU003` (`22,814` SNPs, `onlyAB_2` LLR `47.4 / 12.1 TV`, `22/22` LOCO under nearest-ancestry matching).
- **Rejected population-structure artifacts:** `ULN006 × ULN007` and `ULN007 × ULN010` (`Ulaanzuukh`, undated `MLBA_XiongnuPeriod_LateMedieval`), which had `0.0 cM` four-way pHMM intersection and collapsed from `LLR = 24.3 / 52.2` to `0.0` (`unrelated`) and `9.0 / 2.3 TV` once genome-wide mismatch returned to `1.004–1.008`.

---

## Cross-Panel Lineages & Standalone Artifacts

- **7-panel `1,000`-person comparison (archived release `dcf30796...`):** [`lineages.py`](lineages.py) compared all `163` focal burials against the 7-panel collection (`3` Kazakhstan comparators already present in `jewish.jsonl`, `0` Mongolia overlap), surfacing `Y = N-Y147969` linking `DA220` (`Turgen-2`, Kazakhstan) to Xinjiang `C1650` and Battle of Himera `I10944`, and `Y = R-YP1548` linking the Karaganda Tasmola clan (`AKB001, NUR002, KSH003`) to northern Xinjiang `C4255`.
- **Extended reference tree:** [`outputs/trees.tsv`](outputs/trees.tsv) (`2,006` nodes, extending `28_silk_road/outputs/trees.tsv` with exact YFull 14 and PhyloTree RSRS 17.2 paths for both Study 15 cohorts).
- **Standalone validated registry exports:** [`xiongnu_mongolia/outputs/panel.jsonl`](xiongnu_mongolia/outputs/panel.jsonl) (`77` people, `11` links) + [`evidence.jsonl`](xiongnu_mongolia/outputs/evidence.jsonl), and [`iron_age_kazakhstan/outputs/panel.jsonl`](iron_age_kazakhstan/outputs/panel.jsonl) (`86` people, `11` links) + [`evidence.jsonl`](iron_age_kazakhstan/outputs/evidence.jsonl).
- **Pre-registration, reproduction, and verification:** [`DESIGN.md`](DESIGN.md), [`REPRODUCE.md`](REPRODUCE.md), and offline verifier [`verify.py`](verify.py).
