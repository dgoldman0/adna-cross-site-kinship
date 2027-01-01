"""Small synthetic tests for byte order, identity exclusions and the source boundary."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import ingest
from identity import count_pools, fill, review_pairs
from roster import index, library_summary, read, write
from verify import check_review


class ImportTest(unittest.TestCase):
    def test_byte_order_and_heterozygote(self):
        raw = np.array([0b00101100, 0b10010011], np.uint8)
        np.testing.assert_array_equal(ingest.decode(raw, np.array([0, 1, 2, 3, 4, 7])),
                                      [0, 2, 3, 0, 2, 3])
        with self.assertRaisesRegex(ValueError, "Heterozygous"):
            ingest.decode(raw, np.array([5]))

    def test_target_holes_and_namespace(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            snp = out / "test.snp"
            snp.write_text("".join(f"rs{i} 1 0 {i} A C\n" for i in range(5)))
            rows = [dict(genetic_id="a.TW", master_id="a")]
            alignment = (np.array([0, 2, 3]), np.array([1, 2, 4]),
                         np.array([1, 1, 1]), np.array([True, False, True]), 5)
            with patch.object(ingest, "TARGET", ingest.digest(snp)):
                ingest.pack(rows, {"a.TW": np.array([0b00111110], np.uint8)}, snp,
                            alignment, out / "bundle", out)
            panel = ingest.read_bundle(out / "bundle")
            self.assertEqual(panel.rows[0]["genetic_id"], "akbari4:a.TW")
            self.assertEqual(panel.packed.tolist(), [[0b11001111, 0b10111111]])
            self.assertEqual(read(out / "coverage.tsv")[0]["observed"], "2")

    def test_full_source_boundaries(self):
        data = b"TGENO".ljust(48, b"\0") + bytes([0, 1, 2, 3])
        with tempfile.TemporaryDirectory() as folder, patch.multiple(
                ingest, GENO_BYTES=len(data), ROW_BYTES=2,
                HEADER=hashlib.sha256(data[:48]).hexdigest(),
                GENO_MD5=hashlib.md5(data, usedforsecurity=False).hexdigest()):
            path = Path(folder) / "a.geno"
            path.write_bytes(data)
            with patch.object(ingest, "read", return_value=[]):
                records = ingest.source_records(["x", "y"], path.parent, path, [])
                self.assertEqual(records["y"].tolist(), [2, 3])
            for bad, error in [(data[:-1], "Incomplete"), (b"!" + data[1:], "header"),
                               (data[:-1] + b"!", "MD5")]:
                path.write_bytes(bad)
                with self.assertRaisesRegex(ValueError, error):
                    ingest.verify_geno(path)

    def test_reordered_range(self):
        self.assertEqual(ingest.byte_range(16339), (5036253900, 5036562153))
        with self.assertRaisesRegex(ValueError, "coordinates"), patch.object(
                ingest, "file_pin", return_value={}):
            ingest.source_records(["wrong"] * 16339, Path("."), None, [])

    def test_conflicting_libraries(self):
        r = {"A": "S2.AG.TW", "B": "S1", "D": "L1,L2"}
        a = {"A": "L1", "B": "S1", "C": "S2.AG.TW", "G": "partial", "Y": "F", "U": "H1"}
        b = dict(a, A="L2", G="minus", U="H1a", Y="M")
        result = library_summary(r, [a, b])
        self.assertEqual(result["sex"], "U")
        self.assertEqual(result["tv_only_guard"], 1)
        self.assertEqual(result["mt_library_labels"], "H1,H1a")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            library_summary(r, [a, dict(b, B="S2")])
        with self.assertRaisesRegex(ValueError, "repeated"):
            index([a, b], "B")

    def test_reference_selection(self):
        raw = np.array([[0b01010101], [0b00111000], [0b10110011]], np.uint8)
        selected = np.empty((2, 3), np.uint8)
        fill(selected, raw, [2, 1], np.array([0, 1, 2]))
        np.testing.assert_array_equal(selected, [[1, 2, 0], [0, 2, 1]])
        counts = np.array([[22, 12, 13, 11], [12, 22, 4, 22]])
        self.assertEqual(count_pools(counts, 2), [("capture_capture", 1, 1),
                                                  ("capture_reference", 4, 2)])

    def test_identity_evidence(self):
        with tempfile.TemporaryDirectory() as folder, patch("identity.file_pin"):
            out = Path(folder)
            ref = out / "context" / "merged"
            ref.mkdir(parents=True)
            write(ref / "historical_profiles.tsv", [dict(genetic_id="A", primary_panel="test",
                sex_pedigree="F", mt_branch="H1", y_branch="")])
            one = dict(genetic_id="B", registry_assays="A", registry_match="master_only",
                       sex="F", mt_library_labels="H,H1")
            write(out / "capture.tsv", [one, dict(one, genetic_id="C", registry_assays="",
                                                   registry_match="", mt_library_labels="")])
            pairs = [("A", "akbari4:B"), ("akbari4:B", "akbari4:C")]
            records = [dict(a=a, b=b, chromosome=c, joint=40, mismatches=5 if a == "A" else 1)
                       for a, b in pairs for c in range(1, 23)]
            flags = [dict(a=pairs[1][0], b=pairs[1][1], status="hold", observed_chroms=22,
                          n_le65=22, median_ratio=0.10)]
            write(out / "identity_audit.tsv", flags)
            write(out / "identity_chromosomes.tsv", records)
            review_pairs(out, out)
            first, second = read(out / "identity_review.tsv")
            self.assertEqual((first["status"], first["identifier_match"], first["shared_mt_labels"]),
                             ("unflagged", "master_only", "H1"))
            self.assertEqual((second["status"], second["shared_mt_labels"]), ("hold", ""))
            stats = [dict(pool="capture_capture", flagged=1), dict(pool="capture_reference", flagged=0)]
            check_review(out, set(pairs), flags, records, stats)
            with self.assertRaisesRegex(ValueError, "per-chromosome"):
                check_review(out, set(pairs), flags, records[:-1], stats)


if __name__ == "__main__":
    unittest.main()
