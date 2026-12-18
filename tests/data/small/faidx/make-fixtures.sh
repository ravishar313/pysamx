#!/bin/sh
# Regenerates the derived faidx fixtures (CRLF copies, a multi-block FASTA, bgzipped and gzipped
# copies, truncated/corrupt files and index files made by the reference samtools 1.25).
# The hand-written inputs (multi.fa, reads.fq, ...) are the sources. Run on helium:
#   scripts/hx 'sh tests/data/small/faidx/make-fixtures.sh'
# then copy the new files back. The committed result is what the test cases use.
set -eu
cd "$(dirname "$0")"
D=$(pwd)
IMG=samx-reference:1.25
ref() { docker run --rm -v "$D":/w -w /w "$IMG" "$@"; }

# CRLF line endings (what a FASTA saved on Windows looks like).
sed 's/$/\r/' multi.fa > crlf.fa
sed 's/$/\r/' reads.fq > crlf.fq

# Two sequences, widths 70 and 60, several BGZF blocks when compressed.
awk 'BEGIN {
  srand(42); split("ACGT", b, "");
  for (s = 1; s <= 2; s++) {
    print ">big" s " synthetic";
    w = (s == 1 ? 70 : 60); n = (s == 1 ? 120000 : 90000); line = "";
    for (i = 1; i <= n; i++) {
      line = line b[int(rand() * 4) + 1];
      if (length(line) == w) { print line; line = "" }
    }
    if (line != "") print line
  }
}' > big.fa

# BGZF and plain gzip copies.
ref bgzip -c multi.fa > multi.fa.gz
ref bgzip -c big.fa > big.fa.gz
ref bgzip -c reads.fq > reads.fq.gz
ref bgzip -c crlf.fa > crlf.fa.gz
gzip -nc multi.fa > multi_gzip.fa.gz
head -c 30000 big.fa.gz > big_trunc.fa.gz
# A corrupt block: flip one byte in the middle of the first block's compressed data.
cp big.fa.gz big_corrupt.fa.gz
printf '\377' | dd of=big_corrupt.fa.gz bs=1 seek=500 conv=notrunc 2>/dev/null

# Existing indexes written by samtools (so cases can load them without writing next to the data).
for f in multi.fa lower.fa crlf.fa big.fa reads.fq reads_ml.fq crlf.fq longname.fa noeol.fa; do
  ref samtools faidx "$f"
done
for f in multi.fa.gz big.fa.gz reads.fq.gz crlf.fa.gz; do
  ref samtools faidx "$f"
done
# A malformed index for ok.fa-like content.
cp multi.fa badidx.fa
printf 'seq1\t10\t21\t10\n\n' > badidx.fa.fai
# An index whose offsets point past the end of the file.
cp multi.fa pastend.fa
printf 'seq1\t100\t5000\t10\t11\n' > pastend.fa.fai
# An index with zero line length.
cp multi.fa zeroline.fa
printf 'seq1\t10\t21\t0\t1\n' > zeroline.fa.fai
