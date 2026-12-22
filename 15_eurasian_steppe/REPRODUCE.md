# Reproducing Study 15 (`15_eurasian_steppe`)

All analyses use public `AADR v66.p1` files (`doi:10.7910/DVN/FFIDCW`), pinned `Genetic Kinship 0.2.1` (`9d142de045a9fb4df8bef35cddfc1eeae3bd425b`), the 7-panel `genetic-networks` release (`dcf30796a3b723b9e0aa716a14a69ad2887b56ec6455d699bf11bcc13b4b2a11`), and the pinned YFull 14 (`y.json`) + PhyloTree RSRS 17.2 (`mt.xml`) reference trees. Input sizes and SHA-256 digests are recorded in [`xiongnu_mongolia/outputs/inputs.tsv`](xiongnu_mongolia/outputs/inputs.tsv), [`iron_age_kazakhstan/outputs/inputs.tsv`](iron_age_kazakhstan/outputs/inputs.tsv), and [`outputs/lineage_inputs.tsv`](outputs/lineage_inputs.tsv).

## 1. Offline Verification (No Archive Required)

```bash
python3 -B 15_eurasian_steppe/verify.py
```

To also verify `panel.jsonl` parsing via `genetic_network.model.Panel`:

```bash
python3 -B 15_eurasian_steppe/verify.py --builder /path/to/genetic-network-discovery
```

## 2. Full Re-Scoring From Public `AADR v66.p1`

Place the four public `AADR v66.p1` files (`v66.p1_1240K.aadr.PUB.anno`, `v66.p1_2M_compatibility.aadr.patch.PUB.ind`, `v66.p1_2M_compatibility.aadr.patch.PUB.snp`, `2M.geno.zst`) in `$AADR_DIR`, then run:

```bash
# 1. Extract both cohorts and record SHA-256 checksums
python3 -B 15_eurasian_steppe/cohort.py --archive "$AADR_DIR"

# 2. Run 22-autosome identity audit, 3 adaptive fits per substudy,
#    scoped distant-kinship review, unordered 152-history trios, and panel exports
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B 15_eurasian_steppe/score.py \
    --archive "$AADR_DIR" \
    --builder /path/to/genetic-network-discovery \
    --workers 12

# 3. Run targeted regional + 30-peer nearest-ancestry deep audits
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B 15_eurasian_steppe/audit_leads.py \
    --archive "$AADR_DIR" \
    --builder /path/to/genetic-network-discovery

# 4. Run 1,000-person 7-panel lineage comparison and update outputs/trees.tsv
python3 -B 15_eurasian_steppe/lineages.py \
  --registry /path/to/genetic-networks \
  --builder /path/to/genetic-network-discovery \
  --refs 21_lineage_branches/work/refs

# 5. Run offline verifier
python3 -B 15_eurasian_steppe/verify.py --builder /path/to/genetic-network-discovery
```

On a 12-worker Linux host, `score.py` completes in ~2 minutes and `audit_leads.py` in ~2.5 minutes with zero downloads and `< 250 MB` temporary workspace.
