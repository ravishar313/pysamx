#!/bin/sh
# Rebuild the `samx mpileup` fixtures in this directory with the reference samtools image. Run on
# helium from the repo root:
#   scripts/hx 'sh tests/data/small/mpileup/make.sh'
# then copy tests/data/small/mpileup/ back (hx only syncs tests/expected/ and metrics/).
# The sources are samtools 1.25 test/mpileup (all files; not expected/ or md5/) and
# test/dat/{view.001,mpileup.1,mpileup.2,mpileup.3}.sam (MIT). Everything else is derived from
# them here. mpileup.N.bam are rebuilt from test/dat (whose @SQ matches mpileup.ref.fa), as
# samtools' test.pl does.
set -eu
cd "$(dirname "$0")"
find . -mindepth 1 -maxdepth 1 ! -name make.sh ! -name patch_ids.py -exec rm -rf -- {} +
SRC=/data/shared/samx-env/src/samtools-1.25/test
find "$SRC/mpileup" -mindepth 1 -maxdepth 1 -type f -exec cp -- {} . \;
cp "$SRC/dat/view.001.sam" "$SRC/dat/mpileup.1.sam" "$SRC/dat/mpileup.2.sam" "$SRC/dat/mpileup.3.sam" .
rm -f mpileup.1.bam.bai
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for f in *.fa; do samtools faidx "$f"; done
  for n in 1 2 3; do
    samtools view -b --no-PG -o mpileup.$n.bam mpileup.$n.sam
    samtools index mpileup.$n.bam
    samtools view -C --no-PG -T mpileup.ref.fa -o mpileup.$n.cram mpileup.$n.sam
    samtools index mpileup.$n.cram
    bgzip -c mpileup.$n.sam > mpileup.$n.sam.gz && samtools index -c mpileup.$n.sam.gz
  done
  for s in overlap50 anomalous indels; do
    samtools view -b --no-PG -o $s.bam $s.sam
    # Their @SQ lines do not match mpileup.ref.fa: CRAM without a reference.
    samtools view -C --no-PG --output-fmt-option no_ref=1 -o $s.cram $s.sam
  done
  for s in xx#depth1 xx#depth2 xx#depth3 deep mod1 view.001; do
    samtools view -b --no-PG -o $s.bam $s.sam
  done
  for s in xx#depth1 xx#depth2 xx#depth3 deep; do samtools index $s.bam; done
  samtools index "ce#large_seq.bam"
  # ce#5b.cram is CRAM 2.0, which samx does not read: a CRAM 3 copy (its @SQ do not match ce.fa)
  samtools view -C --no-PG --output-fmt-option no_ref=1 -o "ce#5b3.cram" "ce#5b.bam"
  samtools index "ce#5b3.cram"
  samtools index overlap.bam
  # A smaller sequential input for the option variants (17:1-1200 of mpileup.1)
  samtools view -b --no-PG -o small.bam mpileup.1.bam 17:1-1200 && samtools index small.bam
  # Index files with custom names (-X)
  cp mpileup.1.bam x.bam && samtools index x.bam x_custom.bai
  samtools index -c mpileup.2.bam m2.csi
  # BGZF reference with .fai and .gzi
  bgzip -c mpileup.ref.fa > mpileup.ref.fa.gz && samtools faidx mpileup.ref.fa.gz
  # Read groups of mpileup.1 except ERR013140 (-G)
  samtools view mpileup.1.bam | sed -n "s/.*RG:Z://;s/[^A-Z0-9].*//p" | sort -u | grep -v ERR013140 > rg_excl.txt
  # stdin inputs
  samtools view -h --no-PG -f 16 -o m1_rev.sam mpileup.1.bam
  samtools view -h --no-PG -F 16 -o m1_fwd.sam mpileup.1.bam
'
# File lists (-b): /dev/stdin names the same file in both test environments.
printf "/dev/stdin\n" > list_stdin.txt
printf "/dev/stdin\n/dev/stdin\n" > list_stdin2.txt
printf "file:///dev/stdin\n" > urllist_stdin.txt
printf "/dev/stdin\nnonexist.bam\n" > list_missing.txt
printf "\n/dev/stdin\n\n" > list_blank.txt
# Float, integer, char, hex and array tags for --output-extra (kputd rounding edges)
printf '@SQ\tSN:c\tLN:40\nr0\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:9.999999\tXI:i:-5000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr1\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.0099999\tXI:i:-4000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr2\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:99.99999\tXI:i:-3000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr3\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.000999999\tXI:i:-2000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr4\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:123.001\tXI:i:-1000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr5\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:-2.5\tXI:i:0\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr6\t0\tc\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.00001\tXI:i:1000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr7\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:1234567\tXI:i:2000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr8\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0\tXI:i:3000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr9\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:-0\tXI:i:4000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr10\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:999999.4\tXI:i:5000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr11\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:999999.6\tXI:i:6000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr12\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.00009999\tXI:i:7000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr13\t0\tc\t2\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.12345678\tXI:i:8000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr14\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:1e30\tXI:i:9000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr15\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:9999.9999\tXI:i:10000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr16\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:0.099999999\tXI:i:11000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr17\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:nan\tXI:i:12000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr18\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:inf\tXI:i:13000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\nr19\t0\tc\t3\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tXF:f:-inf\tXI:i:14000\tXA:A:q\tXH:H:1AE3\tXB:B:f,1.5,2\n' > ftag.sam
# --- reference ids, SAM headers, cap_mapq wrap-around (begin) ---
S20=ACGTACGTACGTACGTACGT
Q20=IIIIIIIIIIIIIIIIIIII
# ids_tid.bam / ids_mtid.bam: reference ids samtools cannot write (rbad's tid -5; rmt's mate id
# 9, past n_targets), patched in after indexing (patch_ids.py). Region reads check them too.
{
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:200\n@SQ\tSN:c2\tLN:100\n'
printf 'r1\t0\tc1\t10\t60\t20M\t*\t0\t0\t%s\t%s\n' $S20 $Q20
printf 'rmt\t0\tc1\t20\t60\t20M\tc2\t50\t0\t%s\t%s\n' $S20 $Q20
printf 'rbad\t0\tc1\t30\t60\t20M\t*\t0\t0\t%s\t%s\n' $S20 $Q20
printf 'r4\t0\tc1\t40\t60\t20M\t*\t0\t0\t%s\t%s\n' $S20 $Q20
printf 'r5\t0\tc2\t10\t60\t20M\t*\t0\t0\t%s\t%s\n' $S20 $Q20
} > ids.sam
printf 'c1\t0\t200\nc2\t0\t100\nc1\t15\t25\n' > ids.bed
# SAM inputs after the first are parsed with the first input's header.
R='r%s\t0\t%s\t%s\t60\t8M\t%s\t%s\t0\tACGTACGT\tIIIIIIII\n'
{
printf '@SQ\tSN:c\tLN:40\n@SQ\tSN:d\tLN:40\n'
printf "$R" 1 c 3 '*' 0; printf "$R" 2 d 5 c 9
} > hsq.sam
{
printf '@HD\tVN:1.6\n'
printf "$R" 3 c 4 d 7; printf "$R" 4 d 6 '=' 9
} > nosq.sam
{
printf '@SQ\tSN:d\tLN:40\n'
printf "$R" 5 c 2 d 1; printf "$R" 6 d 6 c 3
} > partsq.sam
printf "$R" 7 c 2 '*' 0 > nohdr.sam
# cap_mapq's int y wraps past 2^31 query bases (SEQ *): wskip's soft clip then sums bytes before
# its qualities and the read is dropped; wcap has no reference bases; w0 is all mismatches.
I=268435455I
I16=$I$I$I$I$I$I$I$I$I$I$I$I$I$I$I$I
{
printf '@SQ\tSN:c\tLN:40\n'
printf 'w0\t0\tc\t2\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n'
printf 'wskip\t0\tc\t3\t60\t%s16S5M\t*\t0\t0\t*\t*\tXA:Z:AAAAAAAAAAAA\n' $I16
printf 'wcap\t0\tc\t4\t60\t%s12I4S\t*\t0\t0\t*\t*\n' $I16
printf 'wh\t0\tc\t5\t60\t268435455H6M\t*\t0\t0\tACGTAC\tIIIIII\n'
} > capwrap.sam
printf '>c\nACGTACGTAACCGGTTACGTACGTAACCGGTTACGTACGT\n' > capwrap.fa
docker run --rm --network=none -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  for b in ids_tid ids_mtid; do samtools view -u --no-PG -o $b.bam ids.sam && samtools index $b.bam; done
  samtools view -b --no-PG -o hsq.bam hsq.sam
  bgzip -c nosq.sam > nosq.sam.gz
  samtools faidx capwrap.fa
'
python3 patch_ids.py ids_tid.bam rbad:-5:.
python3 patch_ids.py ids_mtid.bam rmt:.:9
rm -f ids.sam
# --- reference ids, SAM headers, cap_mapq wrap-around (end) ---
ls -l
du -sh .
