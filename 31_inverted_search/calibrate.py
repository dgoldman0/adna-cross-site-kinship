"""Secondary checks on new trials. No re-selection."""
import numpy as np
from clock import AGES, REPS, correct, trials
from detection import bank
from common import require

BLOCKS = 4


def core_span(g, s, members, refs, bounds):
    _, lo, mid, hi = bounds
    live = bank(g[refs, lo:hi])[3]
    seen = (g[members, lo:hi] < 2)
    bp = np.sort(s.bp[lo:hi][live & (seen.sum(axis=0) >= 2)])
    return dict(first_bp=bp[0], last_bp=bp[-1], gap_bp=np.diff(bp).max(),
                n_sites=len(bp), joint=int((live & seen.all(axis=0)).sum()))


def calibrate(key, tips, sides, offset, stress, training):
    # Use the same blinded validation scores for both cutoffs.
    scores = [trials(key+"/validation/"+str(i), tips, sides, offset, stress)[0]
              for i in range(1, BLOCKS+1)]
    for j in (2,1):
        ix = np.r_[0:REPS, REPS*j:REPS*(j+1)]
        median = np.median(training[ix,0] - training[ix,j])
        counts = []
        for cutoff in (0.,median):
            calls = []
            for trial in scores:
                adjusted = trial.copy()
                adjusted[:,0] -= cutoff
                calls.append([int(c.sum()) for c in correct(adjusted,j)])
            counts.extend(np.sum(calls, axis=0))
        young, old = np.concatenate([(m[ix,0]-m[ix,j]).reshape(2, -1) for m in scores], axis=1)
        old.sort()
        order = np.searchsorted(old,young,"left") + np.searchsorted(old,young,"right")
        auc = order.mean() / (2*len(old))
        require(0<=auc<=1, "Invalid ROC area")
        yield dict(key=key, stress=int(stress), older=int(AGES[j]), per_class=REPS*BLOCKS,
                   threshold=round(float(median),7),auc=round(float(auc),6),
                   zero_young=counts[0],zero_old=counts[1],median_young=counts[2],median_old=counts[3])
