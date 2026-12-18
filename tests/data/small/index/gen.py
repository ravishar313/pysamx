"""Write the SAM sources for the `samx index` fixtures (see make.sh, which converts them with the
reference samtools). Deterministic: a fixed LCG, no `random` module."""

import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

state = 12345


def rnd(n: int) -> int:
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n


def seq(n: int) -> str:
    return "".join("ACGT"[rnd(4)] for _ in range(n))


def write(name: str, header: list[str], reads: list[str]) -> None:
    (out / name).write_text("".join(h + "\n" for h in header) + "".join(r + "\n" for r in reads))


# refs: empty references first, in the middle and last; a dense reference with long spans,
# placed unmapped reads and window-crossing reads; unplaced unmapped reads at the end.
refs_hdr = [
    "@HD\tVN:1.6\tSO:coordinate",
    "@SQ\tSN:chr0\tLN:1000",
    "@SQ\tSN:chr1\tLN:5000000",
    "@SQ\tSN:chr2\tLN:2000",
    "@SQ\tSN:chr3\tLN:300000",
    "@SQ\tSN:chr4\tLN:100",
    "@SQ\tSN:chr5\tLN:50",
]
reads = []
pos = 1
i = 0
while pos < 4_900_000 and i < 5000:
    i += 1
    # clusters with gaps, so some bins stay small and merge, others don't
    pos += rnd(400) if rnd(50) else rnd(60000)
    r = rnd(100)
    if r < 3:
        cigar = f"50M{rnd(300000) + 20000}N50M"
    elif r < 6:
        cigar = "*"
    elif r < 10:
        cigar = f"10S80M{rnd(5000)}D10M"
    else:
        cigar = "100M"
    if cigar == "*":
        reads.append(f"u{i}\t4\tchr1\t{pos}\t0\t*\t=\t{pos}\t0\t{seq(100)}\t*")
    else:
        reads.append(f"r{i}\t0\tchr1\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq(100)}\t*")
for j in range(40):
    reads.append(f"s{j}\t16\tchr3\t{1000 + j * 7000}\t30\t100M\t*\t0\t0\t{seq(100)}\t*")
for j in range(30):
    reads.append(f"n{j}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq(100)}\t*")
write("refs.sam", refs_hdr, reads)
# The same alignments without SEQ: a multi-block BGZF SAM under htslib's 240000-byte
# reader-thread chunk.
write("reads.sam", refs_hdr, [
    "\t".join(f[:9] + ["*", "*"]) for f in (r.split("\t") for r in reads[:4000])
])

# Only unplaced unmapped reads.
write("unmapped_only.sam", ["@SQ\tSN:chr1\tLN:1000"],
      [f"u{j}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII" for j in range(20)])

# Placed unmapped reads mixed with mapped ones, a reference holding only placed unmapped
# reads, then unplaced ones.
write("placed_unmapped.sam", ["@SQ\tSN:chr1\tLN:100000", "@SQ\tSN:chr2\tLN:100000",
                              "@SQ\tSN:chr3\tLN:100000"], [
    "a1\t73\tchr1\t100\t60\t4M\t=\t100\t0\tACGT\tIIII",
    "a1\t133\tchr1\t100\t0\t*\t=\t100\t0\tACGT\tIIII",
    "a2\t0\tchr1\t20000\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "a3\t4\tchr1\t20000\t0\t*\t*\t0\t0\tACGT\tIIII",
    "b1\t4\tchr2\t500\t0\t*\t*\t0\t0\tACGT\tIIII",
    "b2\t4\tchr2\t70000\t0\t*\t*\t0\t0\tACGT\tIIII",
    "c1\t0\tchr3\t5\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "z1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
    "z2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
])

# Header only.
write("empty.sam", ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000",
                    "@SQ\tSN:chr2\tLN:1000"], [])

# Large coordinates: BAI cannot hold positions past 2^29; CSI grows its levels.
write("large.sam", ["@SQ\tSN:chr1\tLN:2000000000"], [
    "l1\t0\tchr1\t1000\t60\t100M\t*\t0\t0\t*\t*",
    "l2\t0\tchr1\t536870000\t60\t100M\t*\t0\t0\t*\t*",
    "l3\t0\tchr1\t536871000\t60\t100M\t*\t0\t0\t*\t*",
    "l4\t0\tchr1\t1500000000\t60\t100M\t*\t0\t0\t*\t*",
])
# Long references, but every read fits a BAI.
write("large_ok.sam", ["@SQ\tSN:chr1\tLN:600000000", "@SQ\tSN:chr2\tLN:4294967295"], [
    "k1\t0\tchr1\t100\t60\t100M\t*\t0\t0\t*\t*",
    "k2\t0\tchr1\t900000\t60\t100M\t*\t0\t0\t*\t*",
    "k3\t0\tchr1\t400000000\t60\t100M\t*\t0\t0\t*\t*",
    "k4\t0\tchr1\t536869000\t60\t100M\t*\t0\t0\t*\t*",
    "k5\t0\tchr2\t1000\t60\t100M\t*\t0\t0\t*\t*",
    "k6\t0\tchr2\t536868000\t60\t100M\t*\t0\t0\t*\t*",
])

# Unsortable inputs.
sq2 = ["@SQ\tSN:chr1\tLN:1000", "@SQ\tSN:chr2\tLN:1000"]
write("noncontig.sam", sq2, [
    "x1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "x2\t0\tchr2\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "x3\t0\tchr1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII",
])
write("nocoor_mid.sam", sq2, [
    "y1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "y2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
    "y3\t0\tchr2\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
])

# A CIGAR with more than 65535 operations: BAM stores it in the CG tag.
n_ops = 70000
long_cigar = "1M1I" * (n_ops // 2)
write("cg.sam", ["@SQ\tSN:chr1\tLN:200000"], [
    "c0\t0\tchr1\t50\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
    f"cg\t0\tchr1\t1000\t60\t{long_cigar}\t*\t0\t0\t{'A' * n_ops}\t*",
    "c2\t0\tchr1\t30000\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
    "c3\t0\tchr1\t40000\t60\t10M\t*\t0\t0\tACGTACGTAC\t*",
])

# BGZF SAM edge cases.
write("noheader.sam", [], [f"h{j}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII" for j in range(5)])
write("nosq_mapped.sam", ["@HD\tVN:1.6"], ["m1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII"])
write("unknown_ref.sam", ["@SQ\tSN:chr1\tLN:1000"], [
    "q1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII",
    "q2\t0\tchrX\t20\t60\t4M\t*\t0\t0\tACGT\tIIII",
])
(out / "not_sam.txt").write_text("hello world\nthis is not an alignment file\n")
