"""One-copy observations on ordered chromosomes. Distances in centimorgans."""
import ctypes as ct
from dataclasses import dataclass
from pathlib import Path
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parent
S3 = ROOT.parent / '03_adaptive_kinship'
SEED = 3500244
REPS = 256
MODES = ('all', 'tv')


def compile_kernel(folder):
    so = Path(folder) / 'fit.so'
    obj = Path(folder) / 'priority.o'
    subprocess.run(['gcc', '-O3', '-fPIC', '-c', str(S3/'marker_priority.c'), '-o', str(obj)], check=True)
    subprocess.run(['g++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-fPIC', '-shared',
                    str(ROOT/'hmm.cpp'), str(obj), '-o', str(so)], check=True)
    lib = ct.CDLL(str(so))
    ptr = np.ctypeslib.ndpointer
    i = ptr(dtype=np.int32, flags='C_CONTIGUOUS')
    f = ptr(dtype=np.float64, flags='C_CONTIGUOUS')
    o = ptr(dtype=np.int8, flags='C_CONTIGUOUS')
    lib.greedy.argtypes = [ct.c_int, f, ct.c_double, i]
    lib.marker_draw.argtypes = [ct.c_int, f, ct.c_double, ct.c_uint64, ct.c_int, i, i, i]
    lib.smooth.argtypes = [ct.c_int, i, f, f, o, ct.c_double, f, f]
    return lib


@dataclass
class Sites:
    chrom: np.ndarray
    cm: np.ndarray
    tv: np.ndarray
    b: np.ndarray  # all and transversion backgrounds x sites
    obs: np.ndarray

    def select(self, lib, mode, draw=0, eligible=None):
        mask = self.tv.copy() if mode == 'tv' else np.ones(len(self.cm), bool)
        if eligible is not None:
            mask &= eligible
        selected = []
        edges = np.searchsorted(self.chrom, np.arange(1, 24))
        for c, (lo, hi) in enumerate(zip(edges, edges[1:]), 1):
            ix = np.flatnonzero(mask[lo:hi])+lo
            if not len(ix):
                continue
            pos = self.cm[ix]
            if np.any(np.diff(pos) < 0):
                raise ValueError('Marker order')
            kept = np.empty(len(pos), np.int32)
            n = lib.greedy(len(ix), pos, .035, kept)
            if draw:
                seed = 0x41444e4100000000 | (draw << 8) | (int(mode == 'tv') << 6) | c
                out = np.empty_like(kept)
                n = lib.marker_draw(len(ix), pos, .035, seed, n, kept, out, np.empty_like(kept))
                if n <= 0:
                    raise ValueError('Priority selection failed')
                kept = out
            selected.append(ix[kept[:n]])
        return np.concatenate(selected)


def grid(panel):
    cells = [(c, np.arange(np.ceil(panel.cm[a]), np.floor(panel.cm[b-1]))+.5)
             for c, a, b in panel.slices]
    return (np.concatenate([np.full(len(x), c, np.int32) for c, x in cells]),
            np.concatenate([x for _, x in cells]))


class Map:
    """Merge retained observations with unobserved evaluation points once."""
    def __init__(self, sites, selected, mode, cells):
        self.ix = selected
        chrom = np.concatenate((sites.chrom[selected], cells[0])).astype(np.int32)
        pos = np.concatenate((sites.cm[selected], cells[1])).astype(float)
        order = np.lexsort((pos, chrom))
        self.c, self.cm = chrom[order], pos[order]
        rev = np.argsort(order)
        self.mark, self.cells = rev[:len(selected)], rev[len(selected):]
        self.b = np.zeros(len(order))
        self.b[self.mark] = sites.b[MODES.index(mode), selected]
        self.obs = np.full(len(order), -1, np.int8)
        if not (np.all((self.c >= 1) & (self.c <= 22)) and
                np.all(np.isfinite(pos)) and np.all(np.isfinite(self.b))):
            raise ValueError('Invalid chromosome or map')

    def fit(self, lib, observations, scale=1., error=0.):
        self.obs[self.mark] = observations[self.ix]
        if not np.all(np.isin(self.obs[self.mark], [0, 1])) or not 0 <= error < .5:
            raise ValueError('Expected mismatch indicators and a flip rate in [0,0.5)')
        b = np.clip(self.b*scale, .005, .495)
        ll, post = np.zeros((22, 4)), np.empty((len(self.c), 3))
        if lib.smooth(len(self.c), self.c, self.cm, b, self.obs, error, ll, post):
            raise ArithmeticError('Invalid probabilities')
        den = np.bincount(self.c, b*(self.obs >= 0), minlength=23)[1:]
        num = np.bincount(self.c, np.maximum(self.obs, 0), minlength=23)[1:]
        # The chromosome diagnostic uses the same markers as each spatial fit.
        rat = num[den > 0]/den[den > 0]
        return ll, post[self.cells], float(rat.std())


def scores(ll, post, sd):
    diff = ll[:, 1]-ll[:, 0]
    leave = diff.sum()-diff
    return dict(delta=diff.sum(), two=(ll[:, 2]-ll[:, 0]).sum(), chr_sd=sd,
                loco_min=leave.min(), loco_max=leave.max(), p2_cm=post[:, 2].sum(),
                high_cm=int((post[:, 2] >= .8).sum()))
