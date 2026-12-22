"""Globus batch and integrity checks with no credentials or external transfers."""
import csv
from hashlib import md5, sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from ena_globus import COLUMNS, HOST, batch, read, verify


class PublicTransfers(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.target = self.folder/"example.bam"
        self.data = b"synthetic whole file"
        self.row = dict(project="test", run="ERR123456", input_id=self.target.name,
                        size_bytes=str(len(self.data)), md5=md5(self.data, usedforsecurity=False).hexdigest(),
                        sha256=sha256(self.data).hexdigest(),
                        url=HOST+"/vol1/run/ERR123/ERR123456/example.bam")

    def manifest(self, *rows):
        path = self.folder/"manifest.tsv"
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        return read(path)

    def test_whole_file_manifests(self):
        for study in ("epi_reads", "saipan", "marianas"):
            rows = read(Path(__file__).parent/"outputs"/study/"inputs.tsv")
            self.assertEqual(len(rows), 4)
            if study == "epi_reads":
                self.assertEqual(sum(int(r["size_bytes"]) for r in rows), 3725805257)
            for line, r in zip(batch(rows), rows, strict=True):
                self.assertEqual(line.split(), ["--external-checksum", r["md5"],
                                                r["url"].removeprefix(HOST), r["input_id"]])

    def test_reject_malformed_and_conflicting_files(self):
        for patch in (dict(run="ERR123458"), dict(input_id="../example.bam"),
                      dict(input_id="--recursive"), dict(size_bytes="0"), dict(md5="-"),
                      dict(sha256="wrong"), dict(url="https://example.org/example.bam")):
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                self.manifest(self.row | patch)
        with self.assertRaises(ValueError):
            self.manifest(self.row, self.row)
        with self.assertRaises(ValueError):
            self.manifest()
        partial = self.folder/"ranges.tsv"
        partial.write_text("file\turl\tfirst\tlast\ttotal\tsha256\n")
        with self.assertRaises(ValueError):
            read(partial)

    def test_verify_each_digest_and_reject_partial_or_linked_files(self):
        rows = self.manifest(self.row)
        with self.assertRaises(ValueError):
            verify(rows, self.folder)
        self.target.write_bytes(self.data[:-1])
        with self.assertRaises(ValueError):
            verify(rows, self.folder)
        self.target.write_bytes(self.data)
        self.assertEqual(verify(rows, self.folder), len(self.data))
        for key in ("md5", "sha256"):
            with self.assertRaisesRegex(ValueError, "Checksum"):
                verify([self.row | {key: "0"*len(self.row[key])}], self.folder)
        other = self.folder/"original"
        self.target.rename(other)
        self.target.symlink_to(other)
        with self.assertRaises(ValueError):
            verify(rows, self.folder)


if __name__ == "__main__":
    unittest.main()
