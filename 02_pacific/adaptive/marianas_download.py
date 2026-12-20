"""Retrieve the nuclear capture reads for the Naton–Anaguan comparison."""
from epi_download import ROOT, download

CACHE = ROOT/"work/marianas"
PROJECT = "PRJEB51180"
IDS = ("I24575", "I24607")
LIBRARIES = ("S24575.Y1.E2.L1", "S24607.Y1.E1.L1")
FILES = (
    ("ERR9612994", "I24575.1240K.bam", 845384615, "5ef7baa5de6f6652c943933e77379e00"),
    ("ERR9612994", "I24575.1240K.bam.bai", 6213352, "aa6f2b66f5373c017064d1881ad5f78b"),
    ("ERR9610906", "I24607.1240K.bam", 976022624, "2682cbc37166a0d16ad8a6b3364071e0"),
    ("ERR9610906", "I24607.1240K.bam.bai", 6201888, "659a916d9541f3ffd6f0931e01a5d6cb"),
)


if __name__ == "__main__":
    download(CACHE, FILES)
