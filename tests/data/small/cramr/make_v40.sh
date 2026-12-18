#!/bin/sh
# CRAM 4.0 fixtures (v40*.cram) for tests/cases/cram_read.toml and the *_cram4 suites.
# htslib 1.25 refuses to write CRAM 4.0 ("Unknown version string; use 1.0, 2.0, 2.1, 3.0 or
# 3.1"), so these are written by samtools 1.25 rebuilt in the build image (samx-tview-build:1.25,
# the reference Dockerfile's build stage) with only that version check widened to 4.0. Expected
# outputs still come from the unmodified reference image, which cannot read them back: its 4.0
# container reader never reads the container length the writer stores, so the first container
# fails ("Container header CRC32 failure") and every command exits 1.
#   scripts/hx 'sh tests/data/small/cramr/make_v40.sh'  (then copy the v40*.cram files back)
set -eu
cd "$(dirname "$0")"
docker run --rm --network=none -v "$PWD:/d" samx-tview-build:1.25 sh -c '
  set -eu
  cp -r /src/samtools-1.25 /tmp/st && cd /tmp/st
  sed -i "s/(major == 3 \&\& (minor == 0 || minor == 1))))/(major == 3 \&\& (minor == 0 || minor == 1)) || (major == 4 \&\& minor == 0)))/" htslib-1.25/cram/cram_io.c
  grep -q "(major == 4 && minor == 0)" htslib-1.25/cram/cram_io.c
  ./configure --without-curses >/dev/null && make -j8 >/dev/null 2>&1
  cd /d
  export REF_PATH=: REF_CACHE=/tmp/ref_cache
  V="/tmp/st/samtools view --no-PG -C"
  $V -T ref.fa -O cram,version=4.0,remove_ur=1 -o v40ext.cram in.sam
  $V -T ref.fa -O cram,version=4.0,embed_ref=1 -o v40emb.cram in.sam
  $V -O cram,version=4.0,no_ref=1 -o v40noref.cram in.sam
'
ls -l v40*.cram
