"""Differential parity probe for AlignmentFile against pinned pysam 0.24.1 oracle."""


def run_probe(mod, data_dir, work_dir):
    AlignmentFile = getattr(mod, "AlignmentFile", None) or mod._pysamx.AlignmentFile

    sorted_bam = data_dir / "view" / "sorted.bam"
    mix_sam = data_dir / "view" / "mix.sam"
    cram_embed = data_dir / "cramr" / "embed2.cram"
    mpileup_bam = data_dir / "mpileup" / "mpileup.3.bam"

    with AlignmentFile(str(sorted_bam), "rb") as af:
        bam_meta = {
            "references": list(af.references),
            "lengths": list(af.lengths),
            "nreferences": af.nreferences,
            "is_bam": af.is_bam,
            "is_cram": af.is_cram,
            "is_sam": af.is_sam,
            "is_read": af.is_read,
            "is_write": af.is_write,
            "category": af.category,
            "format": af.format,
            "compression": af.compression,
            "mode": af.mode.decode("ascii"),
            "has_index": af.has_index(),
            "mapped": af.mapped,
            "unmapped": af.unmapped,
            "nocoordinate": af.nocoordinate,
            "tid_ref1": af.get_tid("ref1"),
            "tid_missing": af.get_tid("missing"),
            "name_0": af.get_reference_name(0),
            "len_ref1": af.get_reference_length("ref1"),
            "valid_ref1": af.is_valid_reference_name("ref1"),
            "valid_missing": af.is_valid_reference_name("missing"),
            "index_stats": [
                [s.contig, s.mapped, s.unmapped, s.total]
                for s in af.get_index_statistics()
            ],
        }
        fetch_counts = {
            "ref1": sum(1 for _ in af.fetch("ref1")),
            "ref2": sum(1 for _ in af.fetch("ref2")),
            "unmapped": sum(1 for _ in af.fetch("*")),
            "ref1_0_500": sum(1 for _ in af.fetch("ref1", 0, 500)),
            "region_1_500": sum(1 for _ in af.fetch(region="ref1:1-500")),
            "tid_0": sum(1 for _ in af.fetch(tid=0)),
            "count_ref1_all": af.count("ref1", read_callback="all"),
            "count_ref1_nofilter": af.count("ref1", read_callback="nofilter"),
            "head_3": sum(1 for _ in af.head(3)),
        }
        af.reset()
        fetch_counts["count_eof_all"] = af.count(until_eof=True, read_callback="all")
        af.reset()
        fetch_counts["count_eof_nofilter"] = af.count(until_eof=True, read_callback="nofilter")

    with AlignmentFile(str(mix_sam), "r") as sf:
        sam_meta = {
            "is_sam": sf.is_sam,
            "format": sf.format,
            "compression": sf.compression,
            "references": list(sf.references),
            "count": sum(1 for _ in sf),
        }

    with AlignmentFile(str(cram_embed), "rc") as cf:
        cram_meta = {
            "is_cram": cf.is_cram,
            "format": cf.format,
            "compression": cf.compression,
            "has_index": cf.has_index(),
            "references": list(cf.references),
            "lengths": list(cf.lengths),
            "index_stats": [
                [s.contig, s.mapped, s.unmapped, s.total]
                for s in cf.get_index_statistics()
            ],
            "count_eof": sum(1 for _ in cf.fetch(until_eof=True)),
            "count_first_contig": sum(1 for _ in cf.fetch(cf.references[0])),
        }

    with AlignmentFile(str(mpileup_bam), "rb") as mf:
        ref = mf.references[0]
        cov0 = mf.count_coverage(ref, 0, 60, quality_threshold=0)
        cov15 = mf.count_coverage(ref, 0, 60, quality_threshold=15)
        coverage = {
            "q0": [list(arr) for arr in cov0],
            "q15": [list(arr) for arr in cov15],
        }

    # BAM write roundtrip parity
    out_bam = work_dir / "rt.bam"
    with AlignmentFile(str(sorted_bam), "rb") as src:
        reads = list(src)
        header = src.header
    with AlignmentFile(str(out_bam), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    with AlignmentFile(str(out_bam), "rb") as rt:
        rt_count = sum(1 for _ in rt)
        rt_refs = list(rt.references)

    return {
        "bam_meta": bam_meta,
        "fetch_counts": fetch_counts,
        "sam_meta": sam_meta,
        "cram_meta": cram_meta,
        "coverage": coverage,
        "roundtrip": {"count": rt_count, "references": rt_refs},
    }
