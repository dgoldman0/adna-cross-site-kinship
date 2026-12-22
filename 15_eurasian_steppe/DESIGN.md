# Study 15 Design — Eurasian Steppe (`15_eurasian_steppe/`)

This design pre-registers two independent Eurasian Steppe kinship networks in public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, zero sequencing downloads), keeping separate rosters and reference populations:

- **Substudy 15A — [Xiongnu-period Mongolia](xiongnu_mongolia/DESIGN.md):** `n ≈ 77` unique `PASS`/non-`_d` Xiongnu-period Mongolian burials (`1700 <= BP <= 2300` or `"xiongnu"` in AADR `Group ID`), with `10` documented AADR internal family controls including cross-site `Atsyn-Gol × Salkhityn-Am` (`AST001 × SKT003/SKT010`), plus wider Mongolia (`1000 <= BP <= 2700`) and external Altai/Tuva/Transbaikal (`Russia`) sensitivity fits.
- **Substudy 15B — [Iron Age Kazakhstan](iron_age_kazakhstan/DESIGN.md):** `n ≈ 86` unique `PASS`/non-`_d` Iron Age Kazakhstan burials (`1750 <= BP <= 2950`, `1000 BCE–200 CE`), with `14` documented AADR internal family controls including the `4`-person cross-site Tasmola family (`Akbeit-1 × Nurken-2 × Karashoky-1`) and the `3`-study `Taldy-2` trio (`DA13 × MJ-51 × TAL003`), plus the narrower `800–300 BCE` (`n ≈ 63`) window and an external Central Asian Steppe (`Kyrgyzstan`/`Uzbekistan`/`Russia-Steppe`) sensitivity fit (explicitly excluding Mongolia).

## Shared Pre-Registered Protocol

1. **Identity & cross-study duplicate guard:** 22-autosome normalized mismatch audit across all pairs (`observed < 22` or `maximum <= 0.65` placed on `identity_hold`). Multi-publication sites (especially `Taldy-2`: `DA13.SG`/`DA13.AG`, `MJ-51.SG`, `TAL003.AG`) are audited for re-sequenced skeletons before biological interpretation.
2. **Adaptive screen & forward/reverse 20-seed stability (`03_adaptive_kinship`):** `adaptive.cross_fit`, `apply_quality`, `regional_fit`, and `stability.execute` (both `reverse=False` and `reverse=True`) on all adaptive triggers (`z >= 4.43`, `z_tv >= 2.0`, `ratio <= 0.95`), all AADR positive controls, and any cross-site pair (`>= 10 km`) with `z >= 3.5` and `z_tv >= 2.0`.
3. **Scoped distant-kinship review (`03_adaptive_kinship/followup/` rules):** Independently review unflagged high-prior pairs without altering the ordinary `ratio <= 0.95` discovery gate: (a) within-site pairs (`< 10 km`) with `>= 100,000` shared markers and `z >= 2.5` & `z_tv >= 2.0`, and (b) open-triangle cluster-closing edges (`A–C` where `A–B` and `B–C` triggered). Every nominated pair undergoes 4-way forward/reverse × all/TV Stage-2 pHMM (`>= 12 cM` common stretch), 22-chromosome LOCO jackknife, `pedigree_model` spans, and 6-class substitution checks.
4. **Unordered 152-history joint trios (`Genetic Kinship 0.2.1` `fit_unordered_trio`):** Run on every connected `>= 3`-person family cluster (ordinary and newly closed distant clusters) across all three possible centre assignments on common `0.05 cM` all-marker and transversion-before-spacing maps.
5. **Registry compatibility & standalone portable panels:** Export validated standalone `panel.jsonl` (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`) and `evidence.jsonl` (`birth` with `"?"` for `sex = U`; `arm` with `"recorded"` / `"screen_segment"` / `"hold"`, `detection: null`) only for pairs passing identity, genome-wide, reproducible-segment (`>= 11/20` fwd & rev), both-allele, and chronological review (`date_gap_yr == 0`), plus uniparental lineage comparison against the `1,000`-person 7-panel `genetic-networks/current` release (`dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11`). Distant-kinship research leads remain outside `panel.jsonl`.
6. **Offline verification (`verify.py`):** Standalone regression verification of SHA-256 manifests, identity holds, control recovery, cross-fit replication, unordered trios, distant-kin audits, and `panel.jsonl` conformance.

## Correction to the interpretation of stability and dates

The two orders in steps 2 and 5 refer to pair scheduling. Each pair
has 20 priority draws. Replaying the schedule must reproduce both votes
and windows. A check from the other end of a chromosome is a separate
sensitivity analysis. In the original step 3 code, chromosome omissions
and substitutions ran only for pairs with a common 12 cM interval or
log likelihood ratios of at least 15 overall and 8 on transversions.
This left two nominated triangle closures without those diagnostics.

Use the archived seven-panel release. Registry birth bounds take
precedence. For explicit burial ranges use ages 0–100 years. Dates on
hold or unknown cannot satisfy the 180-year criterion.
