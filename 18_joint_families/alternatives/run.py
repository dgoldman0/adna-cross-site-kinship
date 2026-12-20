"""Re-evaluate all eligible fourth people on the map selected by A, B and C."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import model as m
import sources as src
from sources import digest, read, write, require


def choices(paths):
    fixed = {r["path"].rsplit("-",1)[0]:r["path"] for r in paths if str(r["primary"])=="1"}
    for r in paths:
        trio = r["path"].rsplit("-",1)[0]
        if trio in fixed:
            yield r["path"],fixed[trio]


def run(args):
    out = args.out
    out.mkdir(parents=True,exist_ok=False)
    args.cache.mkdir(parents=True,exist_ok=False)
    inputs = src.sources(args)
    for p in (HERE/"DESIGN.md",HERE/"run.py",m.HERE/"outputs"/"paths.tsv",
              m.HERE/"outputs"/"code.tsv",m.HERE/"outputs"/"inputs.tsv"):
        inputs.append(dict(input_id=str(p.relative_to(m.BASE)),
                           public_source_accession="Study 18",size_bytes=p.stat().st_size,sha256=digest(p)))
    for r in read(m.HERE/"outputs"/"code.tsv"):
        require(digest(m.HERE/r["file"])==r["sha256"],"Study code changed")
    write(out/"inputs.tsv",inputs)
    labels,people,refs,paths = src.select(args)
    require([{k:str(v) for k,v in p.items()} for p in paths]==read(m.HERE/"outputs"/"paths.tsv"),
            "Changed path selection")
    compare = dict(choices(paths))
    archive = src.decode(args,labels,people,compare)
    release = digest(out/"inputs.tsv")
    print("Paths",len(compare),"trios",len(set(compare.values())),flush=True)
    audits,results,inventory = [],[],[]
    with TemporaryDirectory(dir=args.cache) as tmp:
        fn = m.engine(Path(tmp))
        for path,original in compare.items():
            ids = path.split("-")
            require(len({people[x]["family"] for x in ids})==1,"Different exclusion group")
            data,pos,reference = src.observations(archive,ids[:3])
            trio_hash = src.fingerprint(data)
            data["calls"] = np.column_stack((data["calls"],archive.data[ids[3]][pos]))
            audit = [dict(path=path,**r) for r in src.identity(archive,ids,pos,reference)]
            audits.extend(audit)
            if any(r["status"]!="usable" for r in audit):
                continue
            key = sha256(repr((release,path,trio_hash,reference)).encode()).hexdigest()
            cache = args.cache/(path+".npz")
            sig = src.save(cache,data,key)
            other = src.load(cache,key,sig)
            inventory.append(dict(path=path,original=original,trio=trio_hash,payload=sig,key=key))
            for mode in ("all","tv"):
                keep = data["tv"] if mode=="tv" else slice(None)
                for view in ("trio","four"):
                    fit = m.fit(fn,data,data["calls"],keep,view)
                    replay = m.fit(fn,other,other["calls"],keep,view)
                    require(np.array_equal(fit,replay),"Replay mismatch")
                    n = data["calls"][keep]
                    results.append(dict(path=path,original=original,mode=mode,view=view,sites=len(n),
                                        observed_d=int((n[:,3]<2).sum()),exact=1,
                                        **{h.name:round(v,9) for h,v in zip(m.MODELS,fit.sum(axis=1),strict=True)}))
    for name,rows in (("identity",audits),("scores",results),("cache",inventory)):
        write(out/(name+".tsv"),rows)
    print("Scored",len(inventory),"on the trio maps",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive","recovery","out","cache"):
        parser.add_argument("--"+name,type=Path,required=True)
    run(parser.parse_args())
