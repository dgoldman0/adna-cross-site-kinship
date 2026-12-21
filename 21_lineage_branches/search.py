"""Run the Discovery lineage search on this study's five-panel public release."""

from study import OUT, Path, load, parser


def main():
    p = parser()
    query = p.add_mutually_exclusive_group(required=True)
    query.add_argument("--start")
    query.add_argument("--trio", nargs=3)
    p.add_argument("--system", choices=("mt", "Y"))
    p.add_argument("--backward", action="store_true")
    p.add_argument("--labels-only", action="store_true")
    p.add_argument("--out", type=Path, required=True, help="New output directory")
    args = p.parse_args()
    panel, mapping, sources, records, _ = load(args.registry, args.tool)
    from genetic_network.lineages import read, report
    from genetic_network.workflow import export

    tables = report(
        panel,
        mapping,
        sources=sources,
        records=records,
        start=args.start,
        trio=args.trio,
        system=args.system,
        backward=args.backward,
        labels_only=args.labels_only,
        projection=None if args.labels_only else read(OUT / "projection.jsonl"),
    )
    export(tables, args.out)
    summary = tables["summary"][0][0]
    if args.start:
        print(summary["matched_people"], "distinct people matched.")
        for group in tables["groups"][0]:
            print(group["system"], group["shared"], group["count"], group["members"])
    else:
        print(summary["open_models"], "of", summary["models"], "pedigree models remain open.")


if __name__ == "__main__":
    main()
