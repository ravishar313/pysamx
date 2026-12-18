"""Phase 1C differential parity probe: PileupColumn & PileupRead vs Docker pysam 0.24.1."""


def _open_pileup(mod, target, path, **kwargs):
    if target == "pysam":
        af = mod.AlignmentFile(str(path), "rb" if str(path).endswith(".bam") else "r")
        return af, af.pileup(**kwargs)
    if hasattr(mod, "AlignmentFile") and hasattr(mod.AlignmentFile, "pileup"):
        af = mod.AlignmentFile(str(path), "rb" if str(path).endswith(".bam") else "r")
        return af, af.pileup(**kwargs)
    return None, mod._pysamx.pileup_file(str(path), **kwargs)


def _open_fasta(mod, target, path):
    if target == "pysam":
        return mod.FastaFile(str(path))
    if hasattr(mod, "FastaFile"):
        return mod.FastaFile(str(path))
    return str(path)


def _dump_cols(it, include_reads=False, seq_flags=(False, False, False)):
    rows = []
    for c in it:
        row = {
            "tid": c.tid,
            "reference_id": c.reference_id,
            "reference_name": c.reference_name,
            "pos": c.pos,
            "reference_pos": c.reference_pos,
            "n": c.n,
            "nsegments": c.nsegments,
            "num_aligned": c.get_num_aligned(),
            "seqs": c.get_query_sequences(*seq_flags),
            "quals": c.get_query_qualities(),
            "mapqs": c.get_mapping_qualities(),
            "names": c.get_query_names(),
            "qpos": c.get_query_positions(),
        }
        if include_reads:
            row["reads"] = [
                {
                    "qpos": r.query_position,
                    "qpn": r.query_position_or_next,
                    "indel": r.indel,
                    "is_del": int(r.is_del),
                    "is_refskip": int(r.is_refskip),
                    "is_head": int(r.is_head),
                    "is_tail": int(r.is_tail),
                }
                for r in c.pileups
            ]
        rows.append(row)
    return rows


def run_probe(mod, data_dir, work_dir):
    target = "pysamx" if mod.__name__ == "pysamx" else "pysam"
    mp = data_dir / "mpileup"
    small = mp / "small.bam"
    mp1 = mp / "mpileup.1.bam"
    overlap = mp / "overlap.bam"
    mp_n = mp / "mp_N.sam"
    ref_fa = mp / "mpileup.ref.fa"
    fa = _open_fasta(mod, target, ref_fa)

    result = {}

    # 1. small.bam stepper="all", truncate=True, full base formatting
    af, it = _open_pileup(
        mod, target, small, contig="17", start=0, stop=250, truncate=True, stepper="all", min_base_quality=13
    )
    result["small_all_trunc"] = _dump_cols(it, include_reads=True, seq_flags=(False, True, True))
    if af is not None:
        af.close()

    # 2. small.bam stepper="samtools" with FASTA, BAQ, mark_matches/ends/indels
    af, it = _open_pileup(
        mod,
        target,
        small,
        contig="17",
        start=0,
        stop=700,
        truncate=True,
        stepper="samtools",
        fastafile=fa,
        compute_baq=True,
        min_base_quality=13,
    )
    result["small_samtools_baq"] = _dump_cols(it, include_reads=True, seq_flags=(True, True, True))
    if af is not None:
        af.close()

    # 3. small.bam stepper="samtools" without BAQ, with indel/deletion window (300..304, 601..605)
    for tag, s, e in [("ins_window", 300, 304), ("del_window", 601, 605)]:
        af, it = _open_pileup(
            mod,
            target,
            small,
            contig="17",
            start=s,
            stop=e,
            truncate=True,
            stepper="samtools",
            fastafile=fa,
            compute_baq=False,
            min_base_quality=0,
        )
        result[f"small_{tag}"] = _dump_cols(it, include_reads=True, seq_flags=(True, True, True))
        if af is not None:
            af.close()

    # 4. small.bam region string + truncate=False
    af, it = _open_pileup(
        mod, target, small, region="17:20-30", truncate=False, stepper="all", min_base_quality=13
    )
    result["small_region_notrunc"] = [
        (r["pos"], r["n"], r["num_aligned"]) for r in _dump_cols(it)
    ]
    if af is not None:
        af.close()

    # 5. mpileup.1.bam with stepper="samtools", fastafile, redo_baq=True
    af, it = _open_pileup(
        mod,
        target,
        mp1,
        contig="17",
        start=0,
        stop=200,
        truncate=True,
        stepper="samtools",
        fastafile=fa,
        compute_baq=True,
        redo_baq=True,
        min_base_quality=13,
    )
    result["mpileup1_redo_baq"] = _dump_cols(it, seq_flags=(True, True, True))
    if af is not None:
        af.close()

    # 6. overlap.bam with ignore_overlaps True vs False
    for io_val in (True, False):
        af, it = _open_pileup(
            mod, target, overlap, stepper="all", ignore_overlaps=io_val, min_base_quality=0
        )
        result[f"overlap_io_{int(io_val)}"] = _dump_cols(it, seq_flags=(False, False, False))
        if af is not None:
            af.close()

    # 7. mp_N.sam whole-file pileup with refskips
    af, it = _open_pileup(mod, target, mp_n, stepper="all", min_base_quality=0)
    result["mp_n_refskip"] = _dump_cols(it, include_reads=True, seq_flags=(False, True, True))
    if af is not None:
        af.close()

    # 8. set_min_base_quality in-place on column pos=27
    af, it = _open_pileup(
        mod, target, small, contig="17", start=27, stop=28, truncate=True, stepper="all", min_base_quality=0
    )
    for c in it:
        before = (c.n, c.get_num_aligned(), c.get_query_qualities())
        c.set_min_base_quality(38)
        after = (c.n, c.get_num_aligned(), c.get_query_qualities(), c.get_query_sequences())
        result["set_min_bq"] = [before, after]
    if af is not None:
        af.close()

    if hasattr(fa, "close"):
        fa.close()

    return result
