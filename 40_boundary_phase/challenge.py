"""Revisit the six historical Tàrrega challenges after calibration is frozen.

Preserves original (`primary`) and subsequently selected (`scored`, `interior`)
intervals separately, treats all six loci as unresolved empirical challenges
with no assumed ground truth, and applies no simulation discovery cutoff.
"""
import argparse
from hashlib import sha256
import importlib.util
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
STUDY39 = ROOT.parent / "39_phased_copy"
from panel import BIN_CM, hashed, read, record, require, save  # noqa: E402
from model import classify_event, factored_model  # noqa: E402

LIBRARIES = dict(merged="merged_geno", shotgun="wgs_geno", capture="cap_geno")
ARCHIVE = "PRJEB107193"
REFERENCES = "1000 Genomes Phase 3 hapROH 1240k"
ARRAY = "Behar et al. 2013 PMID 25079123"
HASHES = {
    "bed": "25cd5e2f24d297565b22a26a84dabdfa4863688564885f925133e4cfd74ab6e0",
    "bim": "14db779480560d75806d38fea3be0bdae9d2f8be4bc4ba8fec3b7a6b9e23fe27",
    "fam": "6843a2933eab2bda057c8df642df31c3668eb6c7be2d7cbcfbbb4953654c9c26",
    "raw": "c63f90d298149a1e4fa36d91df2008f19996ff12cc1a8e824a5fed49ac091128",
    "meta": "19430902015b9ffc741cab13e58f5c1dff7661b0390c515f7953aaa16f22bb5b",
    "map": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
}


def _load_s39_model():
    spec = importlib.util.spec_from_file_location("s39_model_ch", STUDY39 / "model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S39_MODEL = _load_s39_model()


def _fmt(v):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "NA"
    return round(float(v), 6)


def _load_sources(a):
    files = read(a.out / "sources.tsv")

    def check(k, path, source):
        row = record(path, source)
        require(row["sha256"] == HASHES[k], k)
        files.append(row)

    check("raw", a.raw, ARCHIVE)
    check("meta", a.meta, ARRAY)
    check("map", a.snp, "AADR v66.p1 doi:10.7910/DVN/FFIDCW")
    for ext in ("bed", "bim", "fam"):
        check(ext, Path(str(a.prefix) + "." + ext), ARRAY)
    for c in (1, 2, 3, 7):
        files.append(record(a.reference / f"chr{c}.hdf5", REFERENCES))
    files.append(record(a.reference / "meta_df_all.csv", REFERENCES))
    for fname in ("targets.tsv", "runs.tsv"):
        files.append(record(STUDY39 / fname, "Study 39 frozen definitions"))
    if a.vasterhus_h5 is not None:
        for c in (14, 22):
            files.append(record(a.vasterhus_h5 / f"anc5_ch{c}.h5", "Study 13 / Västerhus GLIMPSE2"))
    if a.vasterhus_panel is not None:
        for c in (14, 22):
            files.append(record(a.vasterhus_panel / f"ancient{c}.npz", "Study 38 Västerhus panel"))

    # Read strictly the four public coordinate/frequency fields from the marker index.
    with np.load(a.index, allow_pickle=False) as z:
        fields = {k: z[k] for k in ("chrom", "bp37", "af_eur", "is_tv")}
    for k, x in fields.items():
        files.append(
            dict(
                file="marker_index." + k,
                source=f"public {ARCHIVE} grid {x.dtype} C order",
                bytes=x.nbytes,
                sha256=sha256(x.tobytes()).hexdigest(),
            )
        )
    runs = read(STUDY39 / "runs.tsv")
    ids = [r["person"] for r in runs]
    require(
        len(set(ids)) == len(runs) == 4
        and len({r[k] for r in runs for k in ("shotgun", "capture")}) == 8,
        "duplicate library or burial",
    )
    with np.load(a.raw, allow_pickle=False) as z:
        names = z["individuals"].tolist()
        require(len(names) == len(set(names)) == 11 and set(ids) <= set(names), "run identities")
        raw = {k: z[v] for k, v in LIBRARIES.items()}
    for k, y in raw.items():
        require(y.shape == (11, len(fields["bp37"])) and np.isin(y, [0, 2, 3]).all(), k)
        require(
            len({sha256(y[names.index(p)].tobytes()).digest() for p in ids}) == 4,
            "duplicate assay",
        )
    save(a.out / "inputs.tsv", files)
    return fields, raw, names


def _manifest(path):
    out = {k: {} for k in (1, 2, 3, 7)}
    with path.open() as f:
        for row in f:
            _, c, _, p, a, b = row.split()
            if c in ("1", "2", "3", "7"):
                d = out[int(c)]
                d[int(p)] = (a, b) if int(p) not in d else None
    return out


def _load_array(a, needed):
    ids = [s.split()[1] for s in Path(str(a.prefix) + ".fam").read_text().splitlines()]
    require(len(ids) == len(set(ids)) == 1774, "panel identity")
    meta = read(a.meta)
    ix = {}
    for name in needed:
        options = {name} | {r["vcf_id"] for r in meta if r["orig_id"] == name}
        (idx,) = [j for j, x in enumerate(ids) if x in options]
        ix[name] = idx
    require(len(set(ix.values())) == len(needed), "panel duplicates")
    loci = {k: {} for k in (1, 2, 3, 7)}
    with Path(str(a.prefix) + ".bim").open() as f:
        for i, line in enumerate(f):
            c, _, _, p, a1, a2 = line.split()
            if c in ("1", "2", "3", "7"):
                d = loci[int(c)]
                d[int(p)] = (i, a1, a2) if int(p) not in d else None
    path = Path(str(a.prefix) + ".bed")
    with path.open("rb") as f:
        require(f.read(3) == b"\x6c\x1b\x01", "marker-major PLINK")
    bed = np.memmap(path, dtype=np.uint8, mode="r", offset=3, shape=(i + 1, (len(ids) + 3) // 4))
    for name, idx_i in ix.items():
        calls = (bed[:, idx_i // 4] >> (2 * (idx_i % 4))) & 3
        ix[name] = np.array([2, -1, 1, 0], np.int8)[calls]
    require(len({sha256(v.tobytes()).digest() for v in ix.values()}) == len(ix), "duplicate diploids")
    return loci, ix


def _flip(a, b, r, t):
    if {a, b} in ({"A", "T"}, {"C", "G"}):
        return None
    if (a, b) == (t, r):
        return False
    if (a, b) == (r, t):
        return True
    comp = dict(A="T", T="A", C="G", G="C")
    x = (comp.get(a), comp.get(b))
    return False if x == (t, r) else True if x == (r, t) else None


def _evaluate_challenge(a):
    require((a.out / "calibration_params.tsv").is_file(), "freeze calibration first")
    params = {r["layout"]: r for r in read(a.out / "calibration_params.tsv")}

    fields, raw, names = _load_sources(a)
    targets = read(STUDY39 / "targets.tsv")
    required = sorted(
        {p for r in targets for p, k in zip(r["people"].split(","), r["layout"]) if k == "D"}
    )
    loci, dip = _load_array(a, required)
    snp = _manifest(a.snp)

    import h5py

    pops = {r["sample"]: r["pop"] for r in read(a.reference / "meta_df_all.csv")}
    pair_rows, challenge_rows, profile_rows = [], [], []

    for chrom in (2, 1, 3, 7):
        rows = [r for r in targets if int(r["chrom"]) == chrom]
        with h5py.File(a.reference / f"chr{chrom}.hdf5") as f:
            samples = f["samples"].asstr()[:].tolist()
            require(len(set(samples)) == len(samples) == 2504 and set(samples) == set(pops), "ref id")
            pos = f["variants/POS"][:]
            cm = f["variants/MAP"][:].astype(float) * 100.0
            ref = f["variants/REF"].asstr()[:]
            alts = f["variants/ALT"].asstr()[:]
            alt = alts[:, 0]
            eur = np.array([pops[s] in ("CEU", "GBR", "IBS", "TSI", "FIN") for s in samples])
            sel = (pos >= min(int(r["lo"]) for r in rows)) & (pos <= max(int(r["hi"]) for r in rows))
            sel &= (
                (alts[:, 1:] == "").all(axis=1)
                & np.isin(ref, list("ACGT"))
                & np.isin(alt, list("ACGT"))
                & (ref != alt)
            )
            sel &= np.r_[True, np.diff(pos) > 0] & np.r_[np.diff(pos) > 0, True]
            ix = np.flatnonzero(sel)
            geno = f["calldata/GT"][ix, :, :]
            pos, cm, ref, alt = (v[sel] for v in (pos, cm, ref, alt))

        require(np.isin(geno, [0, 1]).all() and np.all(np.diff(cm) >= 0), "phase panel grid")
        tv = np.isin(ref, ["A", "G"]) != np.isin(alt, ["A", "G"])
        index = {}
        for j in np.flatnonzero(fields["chrom"] == chrom):
            p = int(fields["bp37"][j])
            index[p] = j if p not in index else None

        rid = np.full(len(pos), -1, int)
        mapped = np.full((len(pos), len(dip)), -1, np.int8)
        for i, (p, r_al, t_al) in enumerate(zip(pos, ref, alt)):
            j = index.get(int(p))
            pair = snp[chrom].get(int(p))
            if j is not None and pair and set(pair) == {r_al, t_al} and fields["is_tv"][j] == tv[i]:
                rid[i] = j
            lrow = loci[chrom].get(int(p))
            if not lrow:
                continue
            b_idx, a1, a2 = lrow
            rev = _flip(a1, a2, r_al, t_al)
            if rev is None:
                continue
            for col, dvec in enumerate(dip.values()):
                if dvec[b_idx] >= 0:
                    mapped[i, col] = 2 - dvec[b_idx] if rev else dvec[b_idx]

        usable = rid >= 0
        ref_af = geno[:, eur, :].mean(axis=(1, 2))
        corr = float(np.corrcoef(fields["af_eur"][rid[usable]], 1.0 - ref_af[usable])[0, 1])
        require(corr > 0.97, ("raw grid orientation", chrom, corr))

        for row in rows:
            who = row["people"].split(",")
            layout = row["layout"]
            require(len(who) == len(set(who)) == len(layout), "person order")
            target = samples.index(who[0])
            keep = (pos >= int(row["lo"])) & (pos <= int(row["hi"]))
            anchor = geno[:, target, :]
            cm0, cm1 = float(cm[keep][0]), float(cm[keep][-1])
            span_cm = cm1 - cm0
            require(span_cm > 0, "genetic length")
            x = (cm - cm0) / span_cm
            n_bins = max(16, int(round(span_cm / BIN_CM)))

            for library, source in raw.items():
                columns = [2 * anchor[:, 0] + anchor[:, 1]]
                for k, name in zip(layout[1:], who[1:]):
                    if k == "D":
                        columns.append(mapped[:, list(dip).index(name)])
                    else:
                        v = np.full(len(pos), -1, np.int8)
                        rc = source[names.index(name), rid[usable]]
                        v[usable] = np.where(rc == 3, -1, rc == 0)
                        columns.append(v)
                y = np.column_stack(columns)
                obs_last = keep & (columns[-1] >= 0)
                pair_rows.append(
                    dict(
                        case=row["case"],
                        span=row["span"],
                        chrom=chrom,
                        lo=row["lo"],
                        hi=row["hi"],
                        library=library,
                        layout=layout,
                        cm_start=round(cm0, 4),
                        cm_end=round(cm1, 4),
                        length_cm=round(span_cm, 5),
                        n_bins=n_bins,
                        polarity=round(corr, 5),
                        pair_n=int(obs_last.sum()),
                        pair_h0=int((columns[-1][obs_last] != anchor[obs_last, 0]).sum()),
                        pair_h1=int((columns[-1][obs_last] != anchor[obs_last, 1]).sum()),
                    )
                )
                if len(layout) == 2:
                    continue

                valid = keep & (y >= 0).all(axis=1)
                order = np.flatnonzero(valid)
                order = order[np.argsort(hashed(pos[order]), kind="stable")]
                bins_thin = np.floor(cm[order] * 100.0).astype(int) * 2 + tv[order].astype(int)
                use = np.sort(order[np.unique(bins_thin, return_index=True)[1]])

                m = factored_model(layout)
                p_cfg = params[layout]
                tau = float(p_cfg["tau"])
                pen_b, pen_s = float(p_cfg["pen_b"]), float(p_cfg["pen_s"])
                rho_z, rho_phi = float(p_cfg["rho_z"]), float(p_cfg["rho_phi"])
                tc, ttv = float(p_cfg["theta_conf"]), float(p_cfg["theta_tv"])

                refs = {
                    "EUR": eur.copy(),
                    "pooled": np.ones(len(samples), bool),
                    "local": np.array([pops[p] == pops[who[0]] for p in samples]),
                }
                for ref_name, ind in refs.items():
                    ind[target] = False
                    af = (geno[use][:, ind, :].sum(axis=(1, 2)) + 0.5) / (2 * ind.sum() + 1)
                    counts, elig, E = m.evidence(y[use], af, tv[use], x[use], n_bins)
                    E_all = E[0] + E[1]

                    sp_all = m.sumprod(E_all, span_cm, tau=tau, need_per_bin=True)
                    sp_ts = m.sumprod(E[0], span_cm, tau=tau)
                    sp_tv = m.sumprod(E[1], span_cm, tau=tau)
                    vt_all = m.viterbi_dp(E_all, span_cm, pen_b=pen_b, pen_s=pen_s, tau=tau)
                    fh_all = m.fhmm(E_all, span_cm, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
                    s39_rec, _ = S39_MODEL.model(layout).compare(y[use], af, tv[use], x[use], True)

                    sp_call = classify_event(sp_all["post"], sp_ts["post"], sp_tv["post"], elig, tc, ttv)
                    tot_all = E_all.sum(axis=0) * tau
                    tot_tv = E[1].sum(axis=0) * tau
                    excl_last_ix = m.absent[-1]
                    excl_all = float(tot_all[m.C, :].max() - tot_all[excl_last_ix, :].max())
                    excl_tv = float(tot_tv[m.C, :].max() - tot_tv[excl_last_ix, :].max())

                    challenge_rows.append(
                        dict(
                            case=row["case"],
                            span=row["span"],
                            chrom=chrom,
                            layout=layout,
                            library=library,
                            reference=ref_name,
                            reference_n=int(ind.sum()),
                            length_cm=round(span_cm, 5),
                            n_bins=n_bins,
                            ts=int(counts[0].sum()),
                            tv=int(counts[1].sum()),
                            eligible=int(elig),
                            sp_map=sp_all["map_class"],
                            sp_diagnostic_label=sp_call,
                            sp_p_cont=_fmt(sp_all["post"]["continuous"]),
                            sp_p_phase=_fmt(sp_all["post"]["phase_error"]),
                            sp_p_bound=_fmt(sp_all["post"]["genuine_boundary"]),
                            sp_p_comb=_fmt(sp_all["post"]["combined"]),
                            sp_p_bg=_fmt(sp_all["post"]["background_subgroup"]),
                            sp_ts_map=sp_ts["map_class"],
                            sp_tv_map=sp_tv["map_class"],
                            sp_ts_full=_fmt(sp_ts["full_margin"]),
                            sp_tv_full=_fmt(sp_tv["full_margin"]),
                            sp_weaker_full=_fmt(min(sp_ts["full_margin"], sp_tv["full_margin"])),
                            sp_side="left" if sp_all["p_left_any"] >= 0.5 else "right",
                            sp_p_left=_fmt(sp_all["p_left_any"]),
                            sp_b_map_cm=_fmt(cm0 + sp_all["b_any"]["map_cm"]),
                            sp_b_lo_cm=_fmt(cm0 + sp_all["b_any"]["ci_lo"]),
                            sp_b_hi_cm=_fmt(cm0 + sp_all["b_any"]["ci_hi"]),
                            sp_s_map_cm=_fmt(cm0 + sp_all["s_any"]["map_cm"]),
                            sp_s_lo_cm=_fmt(cm0 + sp_all["s_any"]["ci_lo"]),
                            sp_s_hi_cm=_fmt(cm0 + sp_all["s_any"]["ci_hi"]),
                            vt_map=vt_all["map_class"],
                            vt_lead=_fmt(vt_all["lead"]),
                            fh_map=fh_all["map_class"],
                            fh_p_cont=_fmt(fh_all["post"]["continuous"]),
                            fh_p_phase=_fmt(fh_all["post"]["phase_error"]),
                            fh_p_bound=_fmt(fh_all["post"]["genuine_boundary"]),
                            fh_p_comb=_fmt(fh_all["post"]["combined"]),
                            fh_p_bg=_fmt(fh_all["post"]["background_subgroup"]),
                            fh_exp_b=_fmt(fh_all["exp_boundaries"]),
                            fh_exp_s=_fmt(fh_all["exp_switches"]),
                            s39_weaker=s39_rec["phase"],
                            s39_pooled=s39_rec["pooled"],
                            s39_alt=s39_rec["alt"],
                            s39_altcut=s39_rec["altcut"],
                            s39_cut=s39_rec["cut"],
                            excl_last_all=_fmt(excl_all),
                            excl_last_tv=_fmt(excl_tv),
                        )
                    )

                    if library == "merged" and ref_name == "EUR":
                        for bi in range(n_bins):
                            b_lo = cm0 + bi * span_cm / n_bins
                            b_hi = cm0 + (bi + 1) * span_cm / n_bins
                            profile_rows.append(
                                dict(
                                    case=row["case"],
                                    span=row["span"],
                                    bin_idx=bi,
                                    cm_lo=round(b_lo, 4),
                                    cm_hi=round(b_hi, 4),
                                    ts_n=int(counts[0, bi]),
                                    tv_n=int(counts[1, bi]),
                                    sp_p_common=_fmt(sp_all["bin_common"][bi]),
                                    sp_p_col0=_fmt(sp_all["bin_col0"][bi]),
                                    fh_p_common=_fmt(fh_all["bin_common"][bi]),
                                    fh_p_col0=_fmt(fh_all["bin_col0"][bi]),
                                )
                            )

    save(a.out / "tarrega_pairs.tsv", pair_rows)
    save(a.out / "tarrega_challenges.tsv", challenge_rows)
    save(a.out / "tarrega_profiles.tsv", profile_rows)
    print(
        f"Saved Tàrrega challenges: {len(pair_rows)} pairs, {len(challenge_rows)} joint rows, {len(profile_rows)} profile bins",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for name in ("out", "raw", "index", "snp", "reference", "prefix", "meta"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--vasterhus-panel", type=Path, default=None)
    ap.add_argument("--vasterhus-h5", type=Path, default=None)
    _evaluate_challenge(ap.parse_args())
