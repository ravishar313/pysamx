"""Set the reference ids of named records in an uncompressed BAM (`samtools view -u`), in place:
values samtools cannot write itself (below -1). The file keeps its size and BGZF layout (deflate
stored blocks), so an index made before the patch still applies; each changed block gets its
CRC32 recomputed.

    python3 patch_ids.py FILE.bam NAME:TID:MTID [...]   (TID or MTID `.` keeps the value)
"""

import struct
import sys
import zlib

path = sys.argv[1]
edits = {}
for spec in sys.argv[2:]:
    name, tid, mtid = spec.split(":")
    edits[name.encode() + b"\0"] = (tid, mtid)

data = bytearray(open(path, "rb").read())
off = 0
done = set()
while off < len(data):
    xlen = struct.unpack_from("<H", data, off + 10)[0]
    p, bsize = off + 12, None
    while p < off + 12 + xlen:
        slen = struct.unpack_from("<H", data, p + 2)[0]
        if data[p] == 66 and data[p + 1] == 67:
            bsize = struct.unpack_from("<H", data, p + 4)[0]
        p += 4 + slen
    end = off + bsize + 1
    cstart, cend = off + 12 + xlen, end - 8
    changed = False
    for key, (tid, mtid) in edits.items():
        at = data.find(key, cstart, cend)
        if at < 0:
            continue
        # The name follows the 32-byte core (after block_size): refID at -32, next_refID at -12.
        if tid != ".":
            struct.pack_into("<i", data, at - 32, int(tid))
        if mtid != ".":
            struct.pack_into("<i", data, at - 12, int(mtid))
        done.add(key)
        changed = True
    if changed:
        raw = zlib.decompress(bytes(data[cstart:cend]), -15)
        struct.pack_into("<I", data, cend, zlib.crc32(raw))
    off = end
missing = set(edits) - done
if missing:
    sys.exit(f"records not found (or not in stored blocks): {sorted(missing)}")
open(path, "wb").write(data)
