"""Write small mixed-format inputs from the supplied reads for interface checks."""
import csv
import gzip
from pathlib import Path
import sys


def records(path, count):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for _ in range(count):
            name = stream.readline().strip()
            if not name:
                return
            seq = stream.readline().strip()
            stream.readline()
            yield name, seq, stream.readline().strip()


def write_wrapped(path, reads, width):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="\r\n") as stream:
        for name, seq, qual in reads:
            stream.write(name + "\n")
            for i in range(0, len(seq), width):
                stream.write(seq[i:i + width] + "\n")
            stream.write("+\n")
            for i in range(0, len(qual), width + 11):
                stream.write(qual[i:i + width + 11] + "\n")
            stream.write("\n")


def main():
    manifest, long_reads, output = map(Path, sys.argv[1:])
    output.mkdir(parents=True, exist_ok=True)
    with manifest.open() as stream:
        row = next(r for r in csv.DictReader(stream, delimiter="\t") if r["tech"] == "illumina")
    sources = row["files"].split(",")
    for src, dest in zip(sources, ("left reads.fastq", "right reads.fq.gz")):
        write_wrapped(output / dest, records(manifest.parent / src, 5000), 69)
    molecules = list(records(long_reads, 360))
    write_wrapped(output / "molecules A.fq", molecules[:167], 210)
    write_wrapped(output / "molecules B.fq.gz", molecules[167:], 177)
    name, seq, qual = molecules[0]
    write_wrapped(output / "single.fq", [(name, seq[:120], qual[:120])], 59)
    header = "sample\ttech\tfiles\n"
    (output / "single.tsv").write_text(header + "single\tont\tsingle.fq\n")
    (output / "mixed.tsv").write_text(
        header + "A\tillumina\tleft reads.fastq,right reads.fq.gz\n"
        + "B\thifi\tmolecules A.fq\nC\tont\tmolecules B.fq.gz\n",
        newline="\r\n",
    )
    (output / "hifi.tsv").write_text(header + "B\thifi\tmolecules A.fq,molecules B.fq.gz\n")


if __name__ == "__main__":
    main()
