#!/bin/sh
# Rebuild the `samx index` fixtures in this directory with the reference samtools image.
# Run on helium from the repo root: scripts/hx 'sh tests/data/small/index/make.sh'
# (then copy tests/data/small/index/ back, hx only syncs tests/expected/ and metrics/).
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-idxgen.XXXXXX")
python3 gen.py "$T"
docker run --rm --network=none -v "$T:/t" -v "$PWD:/o" samx-reference:1.25 sh -c '
  set -eu
  cd /t
  for s in refs placed_unmapped unmapped_only empty large large_ok noncontig nocoor_mid cg; do
    samtools view -b --no-PG -o /o/$s.bam $s.sam
  done
  for s in refs reads noheader nosq_mapped unknown_ref; do bgzip -c $s.sam > /o/$s.sam.gz; done
  bgzip -c not_sam.txt > /o/not_sam.txt.gz
  head -c 20000 /o/refs.bam > /o/trunc.bam
'
rm -rf "$T"
ls -l
