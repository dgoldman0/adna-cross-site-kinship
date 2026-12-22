"""Rank the same candidates using training evidence only."""
from hashlib import sha256
from ledger import check

RULES = ("reconstruction", "dating", "information", "carriers", "random")


def metrics(r):
    n = int(r["per_age"])
    young, old = ((int(r[a]) + .5*int(r[a+"_tied"]))/n for a in ("young", "old"))
    active, inactive, subset = (int(r[a+"_exact"])/int(r[a]) for a in ("active", "inactive", "subset"))
    return dict(reconstruction=(active+inactive)/2, active=active, inactive=inactive, subset=subset,
                dating=(young+old)/2, young=young, old=old)


def lists(keys, trained):
    train = {r["key"]:metrics(r) for r in trained if r["stress"] == "1" and r["method"] == "nested"}
    check(len(train) == len(keys) == 72, "Training inventory")

    def order(r, rule):
        key = r["key"]
        if rule in ("reconstruction", "dating"):
            return -round(train[key][rule], 12), key
        if rule == "information":
            return -float(r["info"]), key
        if rule == "carriers":
            return -int(r["k"]), -float(r["strength"]), key
        return sha256(key.encode()).digest(), key

    for rule in RULES:
        for i, r in enumerate(sorted(keys, key=lambda v: order(v, rule)), 1):
            yield dict(rule=rule, rank=i, key=r["key"])
