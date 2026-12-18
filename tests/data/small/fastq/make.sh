#!/bin/sh
# Rebuild the `samx fastq` / `samx fasta` fixtures with the reference samtools image. Run on
# helium from the repo root:
#   scripts/hx 'sh tests/data/small/fastq/make.sh'
# then copy tests/data/small/fastq/ back by hand (hx only syncs tests/expected/ and metrics/).
#
# Besides gen.py's SAM files this makes BAM/CRAM versions, a truncated BAM, a BAM without the
# EOF block, a zero-byte file, BAM/CRAM versions of samtools' test/dat/bam2fq.001.sam (with its
# reference rebuilt from test/dat/cram_md5) and copies of test/import/UMI*.expected.sam.
set -eu
cd "$(dirname "$0")"
ST=${SAMTOOLS_SRC:-/data/shared/samx-env/src/samtools-1.25}
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-fqgen.XXXXXX")
python3 gen.py "$T"
for s in pairs index softclip dupq coord hdronly; do cp "$T/$s.sam" .; done
cp "$T/ref.fa" "$T/garbage.txt" "$T/rg_list.txt" "$T/xi_list.txt" .
cp "$ST/test/import/UMI.expected.sam" umi.sam
cp "$ST/test/import/UMI-OX.expected.sam" umi_ox.sam
cp ../samtools/bam2fq.001.sam "$T/"
{
  echo '>ref1'; cat "$ST/test/dat/cram_md5/08c04d512d4797d9ba2a156c1daba468"; echo
  echo '>ref2'; cat "$ST/test/dat/cram_md5/7c35feac7036c1cdef3bee0cc4b21437"; echo
} > bam2fq_ref.fa
: > empty0.bam
docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /o
  samtools faidx ref.fa
  samtools faidx bam2fq_ref.fa
  samtools view -b --no-PG -o pairs.bam pairs.sam
  samtools view -C --no-PG -T ref.fa -o pairs.cram pairs.sam
  bgzip -c pairs.sam > pairs.sam.gz
  samtools view -b --no-PG -o index.bam index.sam
  samtools view -C --no-PG -T ref.fa -o index.cram index.sam
  samtools view -b --no-PG -o softclip.bam softclip.sam
  samtools view -C --no-PG -T ref.fa -o softclip.cram softclip.sam
  samtools view -b --no-PG -o dupq.bam dupq.sam
  samtools view -C --no-PG -T ref.fa -o dupq.cram dupq.sam
  samtools view -b --no-PG -o coord.bam coord.sam
  samtools view -b --no-PG -o long.bam /t/long_src.sam
  samtools view -b --no-PG -o bam2fq.001.bam /t/bam2fq.001.sam
  samtools view -C --no-PG -T bam2fq_ref.fa -o bam2fq.001.cram /t/bam2fq.001.sam
  n=$(wc -c < pairs.bam)
  head -c $((n - 100)) pairs.bam > pairs_trunc.bam
  head -c $((n - 28)) pairs.bam > pairs_noeof.bam
'
rm -rf "$T"
ls -l .
