"""Single-strand bulk reads must survive filtering of the other strand."""
from collections import Counter
import gzip
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


FORWARD = "CTTCCGATCTATGGCGACCTTATCAG"
REVERSE = "CCCGCCTCTCAGTACGTCAGCAG"
LAYOUT = f"""Read Layout:bulk,,,,,
id,seq,expected_length,type,class,whitelist
forw_primer,{FORWARD},,static,,
read,,,variable,read,
poly_a,,,static,poly_a,
rev_primer,{REVERSE},,static,,
"""


def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def check_bulk(binary, root):
    rng = random.Random(577)

    def molecule(length):
        insert = "".join(rng.choices("ACGT", k=length))
        return FORWARD + "G" + insert + "C" + "A" * 17 + REVERSE

    reads = {
        "fwd": molecule(255),
        "rev": revcomp(molecule(249)),
        "pair": molecule(270) + revcomp(molecule(300)),
        "neither": "".join(rng.choices("ACGT", k=200)),
    }

    def quality(seq):
        return "".join(chr(35 + i % 50) for i in range(len(seq)))

    fastq = root / "input.fq"
    with fastq.open("w") as handle:
        for name, seq in reads.items():
            handle.write(f"@{name}\n{seq}\n+\n{quality(seq)}\n")

    def run(name, layout=LAYOUT, debug=False):
        folder = root / name
        folder.mkdir()
        source = folder / "input.csv"
        source.write_text(layout)
        args = [binary, "demux", "-l", str(source), "-q", str(fastq),
                "-d", str(folder), "-o", "out", "-t", "1"]
        if debug:
            args.append("--write-dbg")
        subprocess.run(args, check=True, timeout=30, env=dict(os.environ, RAD_NO_PIGZ="1"))
        output = folder / ("out_dbg.fq.gz" if debug else "out.fq.gz")
        return gzip.decompress(output.read_bytes()).decode().splitlines()

    records = run("normal")
    debug = run("debug", debug=True)
    sigs = gzip.decompress((root / "debug/out_dbg.sig.gz").read_bytes()).decode()
    for tag in (":fwd:F:reverse_FILTERED_NO_STATIC_ELEMENTS>",
                ":rev:R:forward_FILTERED_NO_STATIC_ELEMENTS>"):
        if tag not in sigs:
            raise AssertionError(f"Missing opposite-strand diagnostic {tag}")
    if records != debug:
        raise AssertionError("Normal and debug FASTQ differ")
    ids = Counter(line.split()[0] for line in records[::4])
    if ids != Counter(["@fwd-F", "@rev-R", "@pair-F-CT", "@pair-R-CT"]):
        raise AssertionError(f"Unexpected bulk FASTQ records {ids}")
    for i in range(0, len(records), 4):
        header, seq, plus, qual = records[i:i + 4]
        parent = reads[header[1:].split("-")[0]]
        start = parent.index(seq)
        if (not seq or plus != "+" or "CB:Z:" in header
                or qual != quality(parent)[start:start + len(seq)]):
            raise AssertionError(f"Invalid barcode-free FASTQ record {header}")

    # Bulk layouts may capture a barcode inside a static element.
    masked = LAYOUT.replace(FORWARD, FORWARD[:10] + "NNNN" + FORWARD[14:])
    headers = run("masked", masked)[::4]
    for name, barcode in (("@fwd-F", FORWARD[10:14]), ("@rev-R", revcomp(FORWARD[10:14]))):
        if not any(h.startswith(name + "\t") and f"CB:Z:{barcode}" in h.split() for h in headers):
            raise AssertionError(f"Missing masked barcode on {name}")

    if run("nonbulk", LAYOUT.replace(":bulk", "")):
        raise AssertionError("A non-bulk layout emitted reads without barcodes")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="rad-bulk-") as temp:
        check_bulk(sys.argv[1], Path(temp))
