"""Legacy fwd/rev columns denote pair scheduling. Count the 20 draws once."""


def check_schedule(first, replay):
    # The task label differs. Everything measured for this pair must agree.
    if {k: v for k, v in first.items() if k != "study"} != {
            k: v for k, v in replay.items() if k != "study"}:
        raise ValueError(f"Changed result under reversed pair scheduling: {first['id1']}, {first['id2']}")


def reproducible(row):
    for field in ("priority_votes", "priority_window"):
        if row[field + "_fwd"] != row[field + "_rev"]:
            raise ValueError(f"Schedule replay differs for {row['a']}, {row['b']}: {field}")
    votes = row["priority_votes_fwd"]
    return votes not in ("NA", "", "-") and int(votes) >= 11


def check_export(folder, read):
    """Verify replay columns for every fit, including below-threshold pairs."""
    for path in folder.glob("*_leads.tsv"):
        if path.name != "distant_leads.tsv":
            for row in read(path):
                reproducible(row)
