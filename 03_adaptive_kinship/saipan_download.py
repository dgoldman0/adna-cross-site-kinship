"""Resume the ENA Saipan nuclear capture alignments and indexes with four streams."""
from epi_download import ROOT, download

CACHE = ROOT/"work/saipan"
PROJECT = "PRJEB51180"
IDS = ("I24591", "I24592")
FILES = (
    ("ERR9613005", "I24591.1240K.bam", 1078027624, "84c8f65e574acdc7dab76ef064f6f66c"),
    ("ERR9613005", "I24591.1240K.bam.bai", 6304128, "4cc95b4eff842b6c84343ad48b623536"),
    ("ERR9613006", "I24592.1240K.bam", 1047658115, "66c5bb04191b3a956106a73a431c31d1"),
    ("ERR9613006", "I24592.1240K.bam.bai", 6308168, "d9b403e7ab0ba51fa19fc8c99ba4aa43"),
)


if __name__ == "__main__":
    download(CACHE, FILES)
