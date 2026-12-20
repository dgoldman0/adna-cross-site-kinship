"""Composite log scores for fixed local sharing patterns at biallelic sites."""
import numpy as np

HISTORIES = ('independent', 'AB', 'BC', 'AC', 'common', 'different')


def emissions(counts):
    """Read likelihoods given 0, 1 or 2 copies of the first allele, up to a common factor."""
    a, b = counts
    g = np.array([.01**a * .99**b, .5**(a+b), .99**a * .01**b])
    return g / g.max(axis=0)


def inherited(g, p):
    """Conditional on the inherited copy being second/first, and then marginal."""
    q = 1-p
    x, y = q*g[0]+p*g[1], q*g[1]+p*g[2]
    return x, y, q*x+p*y


def pair(x, y, p):
    shared = (1-p)*x[0]*y[0] + p*x[1]*y[1]
    return np.log(shared/(x[2]*y[2]))


def trio(ga, gb, gc, p):
    a, b, c = [inherited(g, p) for g in (ga, gb, gc)]
    q = 1-p
    free = a[2]*b[2]*c[2]
    common = q*a[0]*b[0]*c[0] + p*a[1]*b[1]*c[1]
    # One copy of B passes to A, the other to C. Marginalize B only once.
    separate = (q*q*a[0]*c[0]*gb[0] + p*p*a[1]*c[1]*gb[2]
                + p*q*(a[0]*c[1]+a[1]*c[0])*gb[1])
    return np.stack((np.zeros_like(p), pair(a, b, p), pair(b, c, p), pair(a, c, p),
                     np.log(common/free), np.log(separate/free)))
