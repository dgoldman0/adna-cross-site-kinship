"""Decode just the registered public controls and reference samples on the compute host."""
import numpy as np

from study import NET, SNP, digest, read, require


class Archive:
    def __init__(self, matrix, snp, people, trios):
        expected = {r["input_id"]:r["sha256"] for r in read(NET/"inputs.tsv")}
        for path,key in ((matrix,"pacific.npz"),(snp,SNP)):
            require(digest(path)==expected[key], "Public input digest mismatch "+key)
        self.decode(matrix, snp, people, trios, {}, 56)

    def decode(self, matrix, snp, people, trios, labels, expected_groups):
        """Decode a checksum-verified archive, optionally resolving coded sample rows."""
        refs = {r["family"]:k for k,r in people.items() if r["representative"]=="1"}
        require(len(refs)==expected_groups,"Changed family set")
        needed = set(refs.values()) | {x for ids in trios.values() for x in ids}
        with np.load(matrix,allow_pickle=False) as data:
            ids = [labels.get(x,x) for x in data["genetic_id"].astype(str).tolist()]
            require(len(set(ids))==len(ids) and needed <= set(ids),"Archive identities")
            raw = data["packed_mat"]
        width = 4*raw.shape[1]
        chrom = np.zeros(width,np.int32)
        bp = np.zeros(width,np.int32)
        cm = np.zeros(width,float)
        tv = np.zeros(width,bool)
        with snp.open() as f:
            for i,line in enumerate(f):
                _,c,d,pos,a,b = line.split()
                c,x = int(c),int(float(pos))
                if (not 1<=c<=22 or c==6 and 25000000<=x<=35000000
                        or c==8 and 7000000<=x<=13000000
                        or a not in set("ACGT") or b not in set("ACGT") or a==b):
                    continue
                chrom[i],bp[i],cm[i] = c,x,float(d)*100
                tv[i] = a+b not in ("CT","TC","AG","GA")
        require((i+4)//4==raw.shape[1],"Archive width")
        pos = np.flatnonzero(chrom)
        pos = pos[np.lexsort((bp[pos],chrom[pos]))]
        repeat = (np.diff(chrom[pos])==0) & (np.diff(bp[pos])==0)
        pos = pos[~(np.r_[repeat,False] | np.r_[False,repeat])]
        self.chrom,self.cm,self.tv = chrom[pos],cm[pos],tv[pos]
        self.bp = bp[pos]
        self.people,self.refs = people,refs
        self.data = {}
        self.ones,self.zeros = np.zeros((2,len(pos)),np.int16)
        unpack = ((np.arange(256)[:,None] >> np.array([6,4,2,0])) & 3).astype(np.uint8)
        for x in sorted(needed):
            alleles = unpack[raw[ids.index(x)]].ravel()[pos]
            require(not np.any(alleles==1),"Diploid call in single-allele input")
            calls = np.where(alleles==3,2,alleles//2).astype(np.uint8)
            self.data[x] = calls
            if x in refs.values():
                self.ones += calls==1
                self.zeros += calls==0

    def observe(self, ids, *, positions=False):
        from joint.inference import Observations
        ones,zeros = self.ones.copy(),self.zeros.copy()
        for group in {self.people[x]["family"] for x in ids}:
            omit = self.data[self.refs[group]]
            ones -= omit==1
            zeros -= omit==0
        calls = np.column_stack([self.data[x] for x in ids])
        valid = (ones+zeros>=14) & (ones>=2) & (zeros>=2) & ((calls<2).sum(axis=1)>=2)
        keep = []
        last = 0
        for i in np.flatnonzero(valid):
            if self.chrom[i]!=last or self.cm[i]-previous>=.05:
                keep.append(i)
                previous,last = self.cm[i],self.chrom[i]
        pos = np.array(keep,dtype=int)
        require(len(np.unique(self.chrom[pos]))==22,"Missing chromosome")
        obs = Observations(self.chrom[pos],self.cm[pos],ones[pos],zeros[pos],calls[pos],self.tv[pos])
        return (obs,pos) if positions else obs
