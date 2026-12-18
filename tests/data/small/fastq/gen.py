"""Generate the `samx fastq` / `samx fasta` SAM fixtures (run by make.sh).

pairs.sam     name-grouped reads: pairs, singletons, READ_OTHER, secondary/supplementary/QC-fail,
              reverse strand, missing qualities, OQ, every aux type, BC/QT, RX/OX, '#' names
index.sam     barcode/quality tags for --i1/--i2/--index-format/-i (separators, mismatched
              lengths, non-Z, lower case, empty, BC on one mate only)
softclip.sam  soft clips (both strands, H, all-S, existing s0, I/D/=/X around them) for --no-sc
dupq.sam      several copies of a read (with and without qualities): which copy is written, and
              samtools' reuse of the record slot that holds the current read name
coord.sam     SO:coordinate (warning only)
hdronly.sam   header, no reads
long.sam      a read with a 70000-operation CIGAR (CG tag in BAM) and aux tags
garbage.txt   not an alignment file
rg_list.txt, xi_list.txt   -D value lists
ref.fa       reference for the CRAM versions
"""

import random
import sys
from pathlib import Path

out = Path(sys.argv[1])
rnd = random.Random(20261205)

CHR1 = "".join(rnd.choice("ACGT") for _ in range(2000))


def wrap(s, n=60):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


(out / "ref.fa").write_text(f">chr1\n{wrap(CHR1)}\n")


def seq_at(pos, n):
    return CHR1[pos - 1:pos - 1 + n]


def quals(n, lo=2, hi=40):
    return "".join(chr(33 + rnd.randint(lo, hi)) for _ in range(n))


def rec(name, flag, rname="*", pos=0, mapq=0, cigar="*", rnext="*", pnext=0, tlen=0,
        seq="*", qual="*", tags=()):
    return "\t".join([name, str(flag), rname, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), seq, qual, *tags])


HDR = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:2000\n@RG\tID:grp1\tSM:s1\n@RG\tID:grp2\tSM:s2\n"


def write(name, lines, hdr=HDR):
    (out / name).write_text(hdr + "".join(l + "\n" for l in lines))


# ---- pairs.sam -------------------------------------------------------------------------------
L = []
# p1: a mapped pair, R2 on the reverse strand, every aux type
s1, s2 = seq_at(101, 11), seq_at(301, 10)
L.append(rec("p1", 99, "chr1", 101, 60, "11M", "=", 301, 210, s1, quals(11), [
    "RG:Z:grp1", "BC:Z:ACGTAC-GTTGCA", "QT:Z:ABCDEF-FEDCBA", "NM:i:0", "MD:Z:11",
    "OQ:Z:" + "#" * 11, "XA:A:x", "Xf:f:1.5", "Xd:B:c,1,-2,3", "XH:H:1AE3", "XI:i:-70000",
    "XS:B:S,1,65535", "XF:B:f,0.25,-1e+10", "RX:Z:AACC-ggtt", "OX:Z:tt+gg", "XZ:Z:"]))
L.append(rec("p1", 147, "chr1", 301, 60, "10M", "=", 101, -210, s2, quals(10), [
    "RG:Z:grp1", "NM:i:1", "MD:Z:5A4", "OQ:Z:" + "%" * 10, "XC:i:255", "Xc:i:-5",
    "Xs:i:-300", "XU:i:4000000000"]))
# p2: unmapped pair, IUPAC and lower-case bases, R2 without qualities
L.append(rec("p2", 77, seq="acgtnRYKMswbdhvN", qual=quals(16), tags=["RG:Z:grp2"]))
L.append(rec("p2", 141, seq="TTTTGGGGC", tags=["RG:Z:grp2", "OQ:Z:ABCDEFGHI"]))
# s1: READ1 whose mate is not in the file; s2: READ2 alone
L.append(rec("s1", 73, "chr1", 500, 30, "8M", "=", 500, 0, seq_at(500, 8), quals(8),
             ["BC:Z:TTAGGC", "QT:Z:IIIIII"]))
L.append(rec("s2", 153, "chr1", 600, 30, "9M", "=", 600, 0, seq_at(600, 9), quals(9),
             ["RG:Z:grp1"]))
# READ_OTHER: single-end forward / reverse / unmapped, both READ1 and READ2, READ1 unpaired
L.append(rec("o1", 0, "chr1", 700, 20, "12M", seq=seq_at(700, 12), qual=quals(12),
             tags=["RG:Z:grp2", "BC:Z:CCGG"]))
L.append(rec("o2", 16, "chr1", 720, 20, "7M", seq=seq_at(720, 7), qual=quals(7)))
L.append(rec("o3", 4, seq="GATTACA", qual=quals(7)))
L.append(rec("o4", 197, seq="GGGAAA", qual=quals(6)))
L.append(rec("o5", 64, seq="CATCAT", qual=quals(6)))
L.append(rec("o6", 128, seq="TAGTAG", qual="*"))
# p3: pair + secondary + supplementary (filtered by default), all with qualities
s3 = seq_at(800, 10)
L.append(rec("p3", 99, "chr1", 800, 60, "10M", "=", 900, 110, s3, quals(10)))
L.append(rec("p3", 147, "chr1", 900, 60, "10M", "=", 800, -110, seq_at(900, 10), quals(10)))
L.append(rec("p3", 355, "chr1", 1200, 0, "10M", "=", 900, 0, s3, quals(10)))
L.append(rec("p3", 2209, "chr1", 1300, 10, "5M5H", "=", 900, 0, s3[:5], quals(5)))
# q1: QC-fail and duplicate flags
L.append(rec("q1", 609, "chr1", 1000, 60, "6M", "=", 1100, 106, seq_at(1000, 6), quals(6),
             ["BC:Z:acgt"]))
L.append(rec("q1", 1683, "chr1", 1100, 60, "6M", "=", 1000, -106, seq_at(1100, 6), quals(6),
             ["BC:Z:acgt"]))
# names for the UMI rules: '#' suffix, ':' after '#', long suffix
L.append(rec("r:1#ACGT", 77, seq="ACGTA", qual=quals(5), tags=["RX:Z:AC-GT"]))
L.append(rec("r:1#ACGT", 141, seq="TGCAT", qual=quals(5), tags=["OX:Z:tt"]))
L.append(rec("u#1:2", 4, seq="AAAAC", qual=quals(5), tags=["RX:Z:gg.cc"]))
L.append(rec("u3", 4, seq="AAAAG", qual=quals(5), tags=["RX:i:5", "OX:Z:CC"]))
# no bases
L.append(rec("z1", 4, tags=["RG:Z:grp1"]))
write("pairs.sam", L)

# ---- index.sam -------------------------------------------------------------------------------
L = []
L.append(rec("i1", 77, seq="AAAACCCC", qual=quals(8),
             tags=["BC:Z:ACGTAC-GGTTAA", "QT:Z:ABCDEF-FEDCBA", "RG:Z:grp1"]))
L.append(rec("i1", 141, seq="GGGGTTTT", qual=quals(8), tags=["RG:Z:grp1"]))
L.append(rec("i2", 77, seq="AACC", qual=quals(4), tags=["RG:Z:grp2"]))
L.append(rec("i2", 141, seq="GGTT", qual=quals(4), tags=["BC:Z:TTTT+CCCC", "QT:Z:abcd+efgh"]))
# no separator: '*' runs on into the next tag
L.append(rec("i3", 77, seq="ACGT", qual=quals(4),
             tags=["BC:Z:ACGTACGT", "QT:Z:IIIIHHHH", "XY:Z:junk"]))
L.append(rec("i3", 141, seq="ACGA", qual=quals(4), tags=["BC:Z:CCCCAAAA", "QT:Z:12345678"]))
L.append(rec("i4", 77, seq="CCCC", qual=quals(4), tags=["BC:Z:acgt-tgca", "QT:Z:abc"]))
L.append(rec("i4", 141, seq="GGGG", qual=quals(4)))
L.append(rec("i5", 77, seq="CCCA", qual=quals(4), tags=["BC:Z:1CGT"]))
L.append(rec("i5", 141, seq="GGGA", qual=quals(4), tags=["BC:Z:TTTT"]))
L.append(rec("i6", 77, seq="CCCT", qual=quals(4), tags=["BC:i:5", "QT:Z:I"]))
L.append(rec("i6", 141, seq="GGGT", qual=quals(4)))
L.append(rec("i7", 77, seq="CCTT", qual=quals(4), tags=["BC:Z:"]))
L.append(rec("i7", 141, seq="GGTT", qual=quals(4)))
L.append(rec("i8", 4, seq="ACACAC", qual=quals(6), tags=["BC:Z:NNAC-GTXX", "QT:Z:!!##-$$%%"]))
L.append(rec("i9", 16, "chr1", 50, 10, "5M", seq=seq_at(50, 5), qual=quals(5),
             tags=["BC:Z:GATC", "QT:Z: ##$"]))
L.append(rec("i10", 77, seq="AAAAT", qual=quals(5), tags=["BC:Z:AC", "QT:Z:AB"]))
L.append(rec("i10", 141, seq="TTTTA", qual=quals(5), tags=["BC:Z:GT", "QT:Z:CD"]))
L.append(rec("i11", 77, seq="AACCT", qual=quals(5), tags=["BC:Z:ACG-TAC", "XB:Z:X"]))
L.append(rec("i11", 141, seq="TTGGA", qual=quals(5), tags=["BC:i:7", "QT:Z:abcdefg"]))
# samtools' '*' index parts skip one byte past the barcode letters and can run into the next aux
# fields (or, for the last field, past the record into stale buffer bytes). A trailing pad tag of
# non-letters keeps every run inside the record.
L = [l + "\tZP:Z:" + "0" * 16 for l in L]
write("index.sam", L)

# ---- softclip.sam ----------------------------------------------------------------------------
L = []
L.append(rec("c1", 99, "chr1", 200, 60, "3S10M2S", "=", 400, 210, seq_at(197, 15), quals(15),
             ["OQ:Z:" + "5" * 15, "NM:i:0"]))
L.append(rec("c1", 147, "chr1", 400, 60, "2S8M4S", "=", 200, -210, seq_at(398, 14), quals(14),
             ["s0:Z:old", "NM:i:0"]))
L.append(rec("c2", 0, "chr1", 250, 60, "5H3S10M", seq=seq_at(247, 13), qual=quals(13)))
L.append(rec("c3", 16, "chr1", 260, 60, "2S3M1I2M1D3M3S", seq=seq_at(258, 14), qual=quals(14),
             tags=["s1:Z:keep"]))
L.append(rec("c4", 0, "chr1", 280, 60, "4S", seq="ACGT", qual=quals(4)))
L.append(rec("c5", 16, "chr1", 300, 60, "8M", seq=seq_at(300, 8), qual=quals(8)))
L.append(rec("c6", 4, seq="ACGTACG", qual=quals(7)))
L.append(rec("c7", 0, "chr1", 320, 60, "1S2=1X3=1S", seq=seq_at(319, 8), qual="*"))
L.append(rec("c8", 16, "chr1", 340, 60, "7S1M", seq=seq_at(333, 8), qual=quals(8),
             tags=["OQ:Z:ABCDEFGH"]))
write("softclip.sam", L)

# ---- dupq.sam --------------------------------------------------------------------------------
L = []
# d1: READ1 first without qualities, then with: the second copy is written, and the freed
# slot (still holding the current name) is reused by d2.
L.append(rec("d1", 77, seq="AAAAAAAAAA", qual="*"))
L.append(rec("d1", 77, seq="CCCCCCCCCC", qual=quals(10)))
L.append(rec("d2", 77, seq="GGGG", qual=quals(4)))
L.append(rec("d2", 141, seq="TTTT", qual=quals(4)))
L.append(rec("d3", 77, seq="ACAC", qual=quals(4)))
L.append(rec("d3", 141, seq="GTGT", qual=quals(4)))
# d4: same, but the next record is much larger (the slot is reallocated)
L.append(rec("d4", 77, seq="AAAA", qual="*"))
L.append(rec("d4", 77, seq="CCCC", qual=quals(4)))
big = "".join(rnd.choice("ACGT") for _ in range(300))
L.append(rec("d5", 77, seq=big, qual=quals(300), tags=["XX:Z:" + "x" * 200]))
L.append(rec("d5", 141, seq=big[:50], qual=quals(50)))
# d6: equal copies (the first is kept), other copies without qualities
L.append(rec("d6", 141, seq="ACGTT", qual=quals(5)))
L.append(rec("d6", 141, seq="TTGCA", qual=quals(5)))
L.append(rec("d6", 77, seq="AAGGT", qual="*"))
L.append(rec("d6", 4, seq="CCCCC", qual="*"))
L.append(rec("d6", 4, seq="GGGGG", qual=quals(5)))
L.append(rec("d7", 4, seq="TTTTT", qual=quals(5)))
write("dupq.sam", L)

# ---- coord.sam / hdronly.sam -----------------------------------------------------------------
L = []
for i in range(6):
    p = 100 + 50 * i
    L.append(rec(f"c{i % 3}", 99 if i < 3 else 147, "chr1", p, 30, "6M", "=", p, 0,
                 seq_at(p, 6), quals(6)))
write("coord.sam", L, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n")
write("hdronly.sam", [])

# ---- long.sam --------------------------------------------------------------------------------
n_ops = 70000
cig = "2S" + "1M1D" * (n_ops // 2 - 1) + "1M"
qlen = 2 + n_ops // 2
lseq = "".join(rnd.choice("ACGT") for _ in range(qlen))
L = [rec("long1", 0, "chr1", 10, 60, cig, seq=lseq, qual=quals(qlen), tags=["RG:Z:grp1", "XA:i:1"]),
     rec("long2", 4, seq="ACGT", qual="IIII")]
(out / "long_src.sam").write_text(
    "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:200000\n@RG\tID:grp1\n"
    + "".join(l + "\n" for l in L))

(out / "garbage.txt").write_text("this is not\nan alignment file\n")

# -D value lists: CRLF and LF lines, an empty line, a value with a trailing space, no final newline
(out / "rg_list.txt").write_bytes(b"grp2\r\n\ngrp9\nx \n")
(out / "xi_list.txt").write_bytes(b"-70000\n255\n4000000000")
