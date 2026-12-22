"""Cross-check all single-allele triple patterns against the pinned toolkit."""
from itertools import product
from pathlib import Path
from hashlib import sha256
import sys

import numpy as np
from likelihood import Scores, signature

REV = "33aad977915ebfb95ebf8a338fb6ad620f76e8cd"


def main(root):
    sys.path.insert(0,str(root.resolve()))
    from genetic_kinship import copies
    assert Path(copies.__file__).resolve() == (root/"genetic_kinship/copies.py").resolve()
    sha = sha256(Path(copies.__file__).read_bytes()).hexdigest()
    if sha != "bac7015f15ef307c39c61eaaabbc0c1db13e823c2004ed1029bd9aa1351cafc4":
        raise ValueError(f"Check the source of genetic_kinship/copies.py against {REV}")
    rows = list(product(range(1,100),range(8)))
    obs = np.array([[(b>>j)&1 for j in range(3)] for _,b in rows])
    grid = np.array([i for i,b in rows])
    expected = copies._scores(copies.TRIPLE,obs,grid/100)
    model = Scores(3,0,0.)
    keys = [signature(r) for r in model.states]
    columns = [keys.index(signature(r)) for r in copies.TRIPLE]
    actual = model.log[(grid-1)*model.size+obs@model.strides][:,columns]
    np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-11)
    print("comparisons",expected.size,"max error",np.max(np.abs(actual-expected)),
          "source",sha256(Path(copies.__file__).read_bytes()).hexdigest())


if __name__=="__main__":
    main(Path(sys.argv[1]))
