"""Read only public inputs. Prepare markers without assigning any inheritance scores."""
from pathlib import Path
import argparse
import csv
import hashlib
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE = "PRJEB55077"
AADR = "AADR v66.p1 doi:10.7910/DVN/FFIDCW"
HIST = ["VK20", "wes056", "mbv111", "mbv190", "mbv250"]
FROZEN = {
    "chr22.vcf.gz": "91aeaf0d1e805cf4223c5cbf12e22afc28db1709054c42bd668337219f8fddcc",
    "pedigree.txt": "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9",
    "population.tsv": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858",
}


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 21), b""):
            h.update(block)
    return h.hexdigest()


def read(p):
    with p.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(p, data):
    with p.open("w", newline="", encoding="utf8") as stream:
        w = csv.DictWriter(stream, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def require(flag, message):
    if not flag:
        raise ValueError(message)


def pedigree(root):
    pedigree = [line.split() for line in (root/"pedigree.txt").read_text().splitlines()[1:]]
    parents = {a: (b, c) for a, b, c, _ in pedigree}
    sex = {a: d for a, _, _, d in pedigree}
    require(len(parents) == len(pedigree) == 3202, "participant identity")
    families = {}
    excluded = set()
    for a, (b, c) in parents.items():
        if (b, c) != ("0", "0"):
            excluded.update([a, b, c])
        if "0" in (b, c):
            continue
        require(len({a,b,c}) == 3 and sex[b] == "1" and sex[c] == "2", (a,b,c))
        families.setdefault((b,c), []).append(a)
    require(len(families)==597 and sum(map(len, families.values()))==602, "families")
    pop = {r["sample"]: (r["pop"], r["super_pop"]) for r in read(root/"population.tsv")}
    require(len(pop)==2504 and set(pop) <= set(parents), "population labels")
    return sorted(parents), sorted(set(pop)-excluded), pop, {k:sorted(v) for k,v in sorted(families.items())}


def modern(root, out):
    from cyvcf2 import VCF
    people, pool, pop, families = pedigree(root)
    vcf = VCF(str(root/"chr22.vcf.gz"), lazy=True)
    names = vcf.samples
    require(sorted(names)==people, "VCF header and pedigree differ")
    calls, positions, genetic, classes = [], [], [], []
    for v in vcf:
        if len(v.ALT)!=1 or not v.is_snp:
            continue
        f = v.INFO.get("AF")
        if f is None or not .05 <= f <= .95:
            continue
        a, b = v.REF, v.ALT[0]
        if a not in "ACGT" or b not in "ACGT" or a==b:
            continue
        cm = v.INFO.get("CM")
        if cm is None or not np.isfinite(cm):
            continue
        g = v.genotype.array()
        if g.shape != (3202,3) or g[:,:2].min()<0 or g[:,:2].max()>1:
            continue
        require(np.all((g[:,2]==1)|(g[:,0]==g[:,1])), "unphased heterozygote")
        positions.append(v.POS)
        genetic.append(cm)
        calls.append(g[:,:2].astype(np.uint8))
        classes.append((a in "AG") != (b in "AG"))
    vcf.close()
    pos, cm = np.array(positions), np.array(genetic)
    keep = np.r_[True,np.diff(pos)>0] & np.r_[np.diff(pos)>0,True]
    print("Modern markers",len(cm),int(keep.sum()),cm.min(),cm.max(),flush=True)
    require(np.all(np.diff(cm[keep])>=0), "marker order")
    hap = np.stack(calls)[keep]
    del calls
    # Record unphased individual identity on the entire eligible chromosome.
    ids = {hashlib.sha256(hap[:,i,:].sum(axis=1,dtype=np.uint8).tobytes()).digest() for i in range(len(names))}
    require(len(ids)==len(names), "duplicate modern chromosome")
    np.savez(out/"modern.npz", names=names, pos=pos[keep], cm=cm[keep],
             tv=np.array(classes)[keep], hap=hap)


def ancient(origin, snp, out):
    import h5py
    pilot = origin/"01_viking_age_pilot"
    array = pilot/"work/viking_aadr_2m.npz"
    roster = pilot/"outputs/viking_roster.tsv"
    files = [snp, array, roster]+[pilot/f"work/stage3_kindred1/ancibd_h5/anc5_ch{c}.h5" for c in (14,22)]
    known = {r["file"]:r for r in read(HERE.parent/"13_parental_transmission/outputs/inputs.tsv")}
    manifest = []
    for p in files:
        r = known[p.name]
        require(digest(p)==r["sha256"],p.name)
        manifest.append(dict(file=p.name,source=r["source"],bytes=p.stat().st_size,sha256=r["sha256"]))
    people = read(roster)
    idx, = [int(r["idx"]) for r in people if r["master_id"]=="wes056" and r["role"]=="PRIMARY"]
    require(people[idx]["genetic_id"]=="wes056.SG" and people[idx]["assessment"]=="Pass","daughter")
    with np.load(array, allow_pickle=False) as z:
        n = int(z["n_snp_2m"])
        packed = z["packed_mat"][idx]
    markers = {14:{},22:{}}
    with snp.open() as stream:
        for j,line in enumerate(stream):
            _, c, _, bp, a, b = line.split()
            if c in ("14","22"):
                d = markers[int(c)]
                d[int(bp)] = (j,a,b) if int(bp) not in d else None
    require(j+1==n, "AADR width")
    for chrom,lookup in markers.items():
        with h5py.File(files[3+int(chrom==22)]) as h:
            require(list(h["samples"].asstr()[:])==HIST, "ancient sample identity")
            pos, cm, af = (h["variants/"+k][:].astype(float) for k in ["POS","MAP","AF_ALL"])
            ref, alt = (h["variants/"+k].asstr()[:] for k in ("REF","ALT"))
            g = h["calldata/GT"][:,1:].sum(axis=2,dtype=np.int8)
            q = np.take_along_axis(h["calldata/GP"][:,1:],g[:,:,None],axis=2)[:,:,0]
        g[q<.99] = -1
        require(len(set(row.tobytes() for row in g.T))==4, "duplicate ancient chromosome")
        observed = np.full(len(pos), -1, np.int8)
        for i,p in enumerate(pos):
            r = lookup.get(int(p))
            if not r or (r[1:]!=(ref[i],alt[i]) and r[1:]!=(alt[i],ref[i])):
                continue
            k,a,b = r
            x = (int(packed[k//4]) >> (6-2*(k%4))) & 3
            if x in (0,2):
                observed[i] = (x==2) ^ (a==ref[i])
        keep = (af>=.05)&(af<=.95)&(ref!=alt)&np.isin(ref,list("ACGT"))&np.isin(alt,list("ACGT"))
        tv = np.isin(ref,["A","G"]) != np.isin(alt,["A","G"])
        # Columns are father, mother, daughter, son.
        np.savez(out/f"ancient{chrom}.npz",pos=pos[keep].astype(int),cm=100*cm[keep],
                 tv=tv[keep],freq=af[keep],g=g[keep][:,[2,1,0,3]], observed=observed[keep])
        print("Ancient map",chrom,int(keep.sum()),int((keep & (observed>=0)).sum()),flush=True)
    return manifest


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--archive",type=Path,required=True)
    parser.add_argument("--snp",type=Path,required=True)
    parser.add_argument("--modern-cache",action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    files = []
    for name, sha in FROZEN.items():
        p = args.inputs/name
        require(digest(p)==sha,name)
        files.append(dict(file=name,source=RELEASE if name!="population.tsv" else "1000 Genomes Phase 3, 20130502",
                          bytes=p.stat().st_size,sha256=sha))
    if not args.modern_cache:
        modern(args.inputs,args.out)
    files.extend(ancient(args.archive,args.snp,args.out))
    for p in [HERE.parent/"13_parental_transmission/outputs"/f for f in ("identity.tsv","inputs.tsv")]:
        files.append(dict(file="study13_"+p.name,source="Study 13",bytes=p.stat().st_size,sha256=digest(p)))
    upstream = read(HERE.parent/"13_parental_transmission/outputs/inputs.tsv")
    files.extend(r for r in upstream if r["file"].startswith("AADR_v66p1"))
    save(args.out/"inputs.tsv",files)


if __name__=="__main__":
    main()
