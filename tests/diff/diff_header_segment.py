"""Differential parity test for Phase 1A: AlignmentHeader, AlignedSegment, and aux tags."""


def run_probe(mod, data_dir, work_dir):
    AlignmentHeader = getattr(mod, "AlignmentHeader", None) or mod._pysamx.AlignmentHeader
    AlignedSegment = getattr(mod, "AlignedSegment", None) or mod._pysamx.AlignedSegment

    # --- AlignmentHeader ---
    hdr_dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 10000},
            {"SN": "chr2", "LN": 5000, "AS": "hg38"},
        ],
        "RG": [{"ID": "rg1", "SM": "s1"}],
        "CO": ["comment1"],
    }
    h = AlignmentHeader.from_dict(hdr_dict)
    h_txt = AlignmentHeader.from_text(str(h))
    h_ref = AlignmentHeader.from_references(["r1", "r2"], [100, 200], text="@HD\tVN:1.6\n")

    header_res = {
        "to_dict": h.to_dict(),
        "eq_text": h.to_dict() == h_txt.to_dict(),
        "references": list(h.references),
        "lengths": list(h.lengths),
        "nreferences": h.nreferences,
        "len": len(h),
        "tid_chr1": h.get_tid("chr1"),
        "tid_missing": h.get_tid("chrZ"),
        "refname_1": h.get_reference_name(1),
        "refname_neg1": h.get_reference_name(-1),
        "reflen_0": h.get_reference_length("chr1"),
        "contains_sq": "SQ" in h,
        "contains_chr1": "chr1" in h,
        "contains_bad": "bad" in h,
        "getitem_sq": h["SQ"],
        "from_ref_refs": list(h_ref.references),
        "from_ref_lens": list(h_ref.lengths),
        "from_ref_lines": [ln for ln in str(h_ref).splitlines() if ln],
    }

    # --- AlignedSegment ---
    empty = AlignedSegment()
    sam_line = (
        "read1\t99\tchr1\t11\t60\t2S3M1I2M2D2M3N2M\t=\t201\t200\t"
        "ACGTAAAACCGG\t56789:;<=>?@\tNM:i:3\tMD:Z:4T0^GG4\tXA:A:Y\tXF:f:1.5\t"
        "XH:H:1A2B\tBI:B:i,-1,2,3\tRG:Z:rg1"
    )
    seg = AlignedSegment.fromstring(sam_line, h)
    counts, blocks = seg.get_cigar_stats()

    # Base modification segment (forward & reverse)
    import array

    mod_fwd = AlignedSegment(h)
    mod_fwd.query_name = "m_fwd"
    mod_fwd.reference_id = 0
    mod_fwd.reference_start = 0
    mod_fwd.query_sequence = "CACACA"
    mod_fwd.cigarstring = "6M"
    mod_fwd.set_tag("MM", "C+m.,0,1;", value_type="Z")
    mod_fwd.set_tag("ML", array.array("B", [200, 128]))

    mod_rev = AlignedSegment(h)
    mod_rev.query_name = "m_rev"
    mod_rev.flag = 16
    mod_rev.reference_id = 0
    mod_rev.reference_start = 0
    mod_rev.query_sequence = "TGTGTG"
    mod_rev.cigarstring = "6M"
    mod_rev.set_tag("MM", "C+m.,0,1;", value_type="Z")
    mod_rev.set_tag("ML", array.array("B", [200, 128]))

    # Tag auto-inference test
    tag_seg = AlignedSegment()
    tag_seg.set_tag("T1", 5)
    tag_seg.set_tag("T2", -5)
    tag_seg.set_tag("T3", 500)
    tag_seg.set_tag("T4", -500)
    tag_seg.set_tag("T5", 100000)
    tag_seg.set_tag("T6", -100000)
    tag_seg.set_tag("T7", 1.25)
    tag_seg.set_tag("T8", "A")
    tag_seg.set_tag("T9", [1, 2, 3])
    tag_seg.set_tag("T0", [-1, 2, 3])

    def _ser_mods(d):
        if d is None:
            return None
        return {f"{k[0]}|{k[1]}|{k[2]}": [list(x) for x in v] for k, v in sorted(d.items())}

    def _ser_tags(lst):
        out = []
        for item in lst:
            tag, val, typ = item
            if hasattr(val, "typecode"):
                val = [val.typecode, list(val)]
            out.append([tag, val, typ])
        return out

    # Reverse seq/qual check
    import copy

    seg_rev = copy.copy(seg)
    seg_rev.is_reverse = True

    segment_res = {
        "empty": [
            empty.query_name,
            empty.flag,
            empty.reference_id,
            empty.reference_name,
            empty.reference_start,
            empty.reference_end,
            empty.reference_length,
            empty.mapping_quality,
            empty.cigartuples,
            empty.cigarstring,
            empty.next_reference_id,
            empty.next_reference_name,
            empty.next_reference_start,
            empty.template_length,
            empty.query_sequence,
            empty.query_qualities,
            empty.query_qualities_str,
            empty.query_length,
            empty.infer_query_length(),
            empty.infer_read_length(),
            empty.modified_bases,
        ],
        "fields": {
            "qname": seg.query_name,
            "flag": seg.flag,
            "tid": seg.reference_id,
            "rname": seg.reference_name,
            "pos": seg.reference_start,
            "end": seg.reference_end,
            "rlen": seg.reference_length,
            "mapq": seg.mapping_quality,
            "cigar": [list(t) for t in seg.cigartuples],
            "cigarstring": seg.cigarstring,
            "mtid": seg.next_reference_id,
            "mrname": seg.next_reference_name,
            "mpos": seg.next_reference_start,
            "tlen": seg.template_length,
            "seq": seg.query_sequence,
            "qual_list": list(seg.query_qualities),
            "qual_str": seg.query_qualities_str,
            "qual_alias": seg.qual,
            "qlen": seg.query_length,
            "qstart": seg.qstart,
            "qend": seg.qend,
            "qalen": seg.qlen,
            "qaseq": seg.query_alignment_sequence,
            "qaqual": list(seg.query_alignment_qualities),
            "infer_qlen": seg.infer_query_length(),
            "infer_rlen": seg.infer_read_length(),
            "bin": seg.bin,
        },
        "aliases": {
            "pos": seg.pos,
            "tid": seg.tid,
            "rname": seg.rname,
            "mrnm": seg.mrnm,
            "mpos": seg.mpos,
            "tlen": seg.tlen,
            "mapq": seg.mapq,
            "qname": seg.qname,
            "seq": seg.seq,
            "alen": seg.alen,
            "aend": seg.aend,
        },
        "flags": [
            seg.is_paired,
            seg.is_proper_pair,
            seg.is_unmapped,
            seg.mate_is_unmapped,
            seg.is_reverse,
            seg.mate_is_reverse,
            seg.is_read1,
            seg.is_read2,
            seg.is_secondary,
            seg.is_qcfail,
            seg.is_duplicate,
            seg.is_supplementary,
            seg.is_forward,
            seg.mate_is_forward,
            seg.is_mapped,
            seg.mate_is_mapped,
        ],
        "blocks": [list(b) for b in seg.get_blocks()],
        "overlap": [seg.get_overlap(12, 18), seg.get_overlap(100, 200)],
        "ref_pos": seg.get_reference_positions(),
        "ref_pos_full": seg.get_reference_positions(full_length=True),
        "aligned_pairs": [list(p) for p in seg.get_aligned_pairs()],
        "aligned_pairs_match": [list(p) for p in seg.get_aligned_pairs(matches_only=True)],
        "aligned_pairs_seq": [list(p) for p in seg.get_aligned_pairs(with_seq=True)],
        "ref_seq": seg.get_reference_sequence(),
        "cigar_stats": [list(counts), list(blocks)],
        "fwd_seq": seg_rev.get_forward_sequence(),
        "fwd_qual": list(seg_rev.get_forward_qualities()),
        "tags": _ser_tags(seg.get_tags(with_value_type=True)),
        "auto_tags": _ser_tags(tag_seg.get_tags(with_value_type=True)),
        "to_string": seg.to_string(),
        "to_dict": seg.to_dict(),
        "from_dict_eq": AlignedSegment.from_dict(seg.to_dict(), h) == seg,
        "mods_fwd": [
            _ser_mods(mod_fwd.modified_bases),
            _ser_mods(mod_fwd.modified_bases_forward),
        ],
        "mods_rev": [
            _ser_mods(mod_rev.modified_bases),
            _ser_mods(mod_rev.modified_bases_forward),
        ],
    }

    return {"header": header_res, "segment": segment_res}
