# Reproducing the maternal transmission comparisons

Use these commands from the repository root with Python 3.11 or newer,
with assertions enabled. The three offline checks use the standard
library. They verify archived table hashes and available local inputs,
recompute agreement and peer decisions from the counts, and reconcile
the registry totals and combinations of children. They read no
genotypes.

```bash
Q=13_parental_transmission
A=63_karasuk3_consensus_snowball/asparn_schletz
V=$Q/vasterhus_chr14
N=$Q/network_inventory
python3 -B "$A/verify.py"
python3 -B "$V/verify.py"
python3 -B "$N/verify.py"
```

## Public inputs

The manifests for [Asparn-Schletz](../63_karasuk3_consensus_snowball/asparn_schletz/outputs/inputs.tsv),
[Västerhus](vasterhus_chr14/outputs/inputs.tsv) and the
[network inventory](network_inventory/outputs/inputs.tsv) identify
the files by SHA-256 digest. Use the following shell variables to
supply their locations. Keep the inputs read-only.

| Variable | Contents |
|---|---|
| `release` | Registry release whose `checksums.tsv` has SHA-256 digest beginning `a3e4119d`, including the merged pedigree and relationships |
| `tools` | The discovery toolkit's `tools/experimental` directory containing the two scripts named in the manifests |
| `aadr` | [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) directory containing `2M.geno.zst` and the 2M compatibility individual index |
| `anno`, `ind`, `snp` | Paths to the public 1240K annotation, 2M compatibility individual index and matching marker file |
| `cache` | [Study 63](../63_karasuk3_consensus_snowball/README.md) directory containing `loci_all22_8cm.tsv`, `diploid_karasuk3` and `target_32panel_dated` |
| `viking` | The archived `viking_aadr_2m.npz` subset of Study 1 |
| `archive` | The [Study 1 imputed files](REPRODUCE.md#inputs) for chromosomes 14 and 22 with prefixes `anc5` and `full111` |
| `tk` | Python with NumPy and the recorded toolkit versions. The genotype stream also needs `zstdcat` on the executable path. |
| `st` | Python with NumPy and h5py for reading the imputed files and recounting alleles |

The [version record](vasterhus_chr14/outputs/versions.tsv) gives both
environments. The identity steps check the imports and installed
versions of Adaptive Kinship 0.4.0, Genetic Kinship 0.2.3 and Genetic
Network Discovery 0.8.3. Each stops on an unresolved identity flag
across the 22 autosomes. The registry inventory needs NumPy and the two
public metadata files. It reads the merged catalogue and checks that
the pedigree and relationship records agree on all parent–child pairs.

## Rebuild in a fresh directory

Run the two genotype analyses on a compute host. Each uses one worker.
The Västerhus analysis consumes the identity check from the same run.
Check both exit codes before continuing. The registry comparison runs
separately.

```bash
set -eu
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 "$tk" -B "$A/run.py" --release "$release" --toolkit "$tools" \
  --snp "$snp" --aadr "$aadr" --cache "$cache" --out "$out/asparn" &
a_job=$!
(
  nice -n 15 "$tk" -B "$V/identity.py" --release "$release" --toolkit "$tools" \
    --snp "$snp" --genotypes "$viking" --out "$out/ready" &&
  nice -n 15 "$st" -B "$V/run.py" --prepared "$out/ready" --archive "$archive" \
    --snp "$snp" --genotypes "$viking" --out "$out/vasterhus"
) &
v_job=$!
status=0
wait "$a_job" || status=1
wait "$v_job" || status=1
test "$status" = 0
"$tk" -B "$N/run.py" --release "$release" --anno "$anno" --ind "$ind" --out "$out/network"
diff -qr "$N/outputs" "$out/network"
diff -qr "$V/outputs" "$out/vasterhus"
diff -qr -x halves.tsv "$A/outputs" "$out/asparn"
```

The [separate recount](recount_intervals.py) decodes the packed alleles
one position at a time. It checks the Swedish predictions against
the actual base letters and the Austrian predictions against the
diploid family array. It compares each primary peer's joint counts
with the saved tables, including both Austrian halves. It also runs
the [exploratory substitutions](../63_karasuk3_consensus_snowball/asparn_schletz/HALVES.md).
The [recount hashes](../63_karasuk3_consensus_snowball/asparn_schletz/recount.sha256)
cover the procedure, code and two primary input manifests.

```bash
nice -n 15 "$st" -B "$Q/recount_intervals.py" --snp "$snp" \
  --family "$cache/diploid_karasuk3/panel.npz" \
  --catalog "$cache/target_32panel_dated/panel.npz" \
  --viking "$viking" --five "$archive/anc5_ch14.h5" \
  --roster 01_viking_age_pilot/outputs/viking_roster.tsv --out "$out/asparn/halves.tsv"
python3 -B "$A/verify.py" "$out/asparn"
python3 -B "$V/verify.py" "$out/vasterhus"
python3 -B "$N/verify.py" "$out/network"
```

To regenerate the PNG and PDF figures from the archived tables, use
Matplotlib with `python3 -B "$A/figure.py"` and `python3 -B "$V/figure.py"`.
The printed peer differences are percentage points. Each table stores
them as fractions, with equal weight for every usable peer. An entry
of `.` in a result column means the comparison could not be evaluated.
