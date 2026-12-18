"""Differential parity probe for Phase 1D against pinned pysam 0.24.1."""

import os


def _resolve(mod, name: str):
    return getattr(mod, name, None) or getattr(mod._pysamx, name)


def run_probe(mod, data_dir, work_dir):
    FastaFile = _resolve(mod, "FastaFile")
    FastxFile = _resolve(mod, "FastxFile")
    BGZFile = _resolve(mod, "BGZFile")

    faidx_dir = data_dir / "faidx"
    view_dir = data_dir / "view"
    res: dict[str, object] = {}

    # 1. FastaFile parity (plain, .fa.gz, crlf, noeol)
    fa_cases = {}
    for fname in ("multi.fa", "multi.fa.gz", "crlf.fa", "noeol.fa", "big.fa.gz"):
        p = faidx_dir / fname
        with FastaFile(str(p)) as fa:
            refs = list(fa.references)
            entry = {
                "filename_type": type(fa.filename).__name__,
                "filename_base": os.path.basename(os.fsdecode(fa.filename)),
                "references": refs,
                "lengths": list(fa.lengths),
                "nreferences": fa.nreferences,
                "len": len(fa),
                "closed_open": fa.closed,
                "is_open_open": fa.is_open(),
                "contains_first": refs[0] in fa,
                "contains_missing": "no_such_ref" in fa,
                "ref0_len": fa.get_reference_length(refs[0]),
                "fetch_0_5": fa.fetch(refs[0], 0, 5),
                "fetch_none_5": fa.fetch(refs[0], None, 5),
                "fetch_2_none": fa.fetch(refs[0], 2, None),
                "fetch_empty": fa.fetch(refs[0], 3, 3),
                "fetch_past_end": fa.fetch(refs[0], 0, 1000000),
                "fetch_beyond": fa.fetch(refs[0], 999999, 1000010),
                "region_1_5": fa.fetch(region=f"{refs[0]}:1-5"),
                "getitem_prefix": fa[refs[0]][:20],
            }
            for label, fn in (
                ("err_missing_ref", lambda: fa.fetch("missing")),
                ("err_missing_len", lambda: fa.get_reference_length("missing")),
                ("err_noargs", lambda: fa.fetch()),
                ("err_neg_start", lambda: fa.fetch(refs[0], -1, 5)),
                ("err_swapped", lambda: fa.fetch(refs[0], 5, 2)),
            ):
                try:
                    fn()
                    entry[label] = "NO_ERROR"
                except Exception as exc:
                    entry[label] = type(exc).__name__
            fa_cases[fname] = entry
        fa_cases[fname]["closed_after"] = fa.closed
        fa_cases[fname]["is_open_after"] = fa.is_open()
    res["fasta"] = fa_cases

    # 2. FastxFile & FastqProxy parity
    fx_cases = {}
    for fname in ("multi.fa", "multi.fa.gz", "crlf.fa", "reads.fq", "reads.fq.gz", "reads_ml.fq"):
        p = faidx_dir / fname
        with FastxFile(str(p)) as fx:
            items = []
            for r in fx:
                qa = r.get_quality_array()
                items.append(
                    {
                        "name": r.name,
                        "comment": r.comment,
                        "sequence": r.sequence,
                        "quality": r.quality,
                        "qual_array": None if qa is None else list(qa),
                        "str": str(r),
                    }
                )
            fx_cases[fname] = {
                "filename_type": type(fx.filename).__name__,
                "filename_base": os.path.basename(fx.filename),
                "records": items,
            }
    res["fastx"] = fx_cases

    # 3. BGZFile parity
    bgz_path = work_dir / "parity.bgz"
    with BGZFile(str(bgz_path), "wb") as bw:
        n1 = bw.write(b"hello\nworld\n")
        t1 = bw.tell()
        closed_open = bw.closed
    closed_after = bw.closed

    with BGZFile(str(bgz_path), "r") as br:
        r5 = br.read(5).decode("ascii")
        tr5 = br.tell()
        rl1 = br.readline().decode("ascii")
        trl1 = br.tell()
        rl2 = br.readline().decode("ascii")
        rl_eof = br.readline().decode("ascii")
        sk0 = br.seek(0)
        all_bytes = br.read().decode("ascii")
        t_eof = br.tell()
        br.seek(0)
        iter_lines = [line.decode("ascii") for line in br]

    bgz_file_data_end = os.path.getsize(bgz_path) - 28
    # Also verify bit-for-bit tell()/seek() parity on a shared fixture BGZF file.
    shared_bgz = str(faidx_dir / "big.fa.gz")
    with BGZFile(shared_bgz, "r") as sbr:
        s_head = sbr.read(100).decode("ascii")
        s_tell1 = sbr.tell()
        s_chunk = sbr.read(70000).decode("ascii")
        s_tell2 = sbr.tell()
        s_sk = sbr.seek(s_tell1)
        s_re = sbr.read(50).decode("ascii")

    res["bgzf"] = {
        "n1": n1,
        "t1": t1,
        "closed_open": closed_open,
        "closed_after": closed_after,
        "r5": r5,
        "tr5": tr5,
        "rl1": rl1,
        "trl1": trl1,
        "rl2": rl2,
        "rl_eof": rl_eof,
        "sk0": sk0,
        "all": all_bytes,
        "t_eof_matches_data_end": t_eof == (bgz_file_data_end << 16),
        "t_eof_block_offset": t_eof & 0xFFFF,
        "iter_lines": iter_lines,
        "shared_head_len": len(s_head),
        "shared_tell1": s_tell1,
        "shared_chunk_len": len(s_chunk),
        "shared_tell2": s_tell2,
        "shared_sk": s_sk,
        "shared_re": s_re,
    }

    # 4. samtools CLI parity (flagstat, view -c)
    cli_mod = mod._cli if hasattr(mod, "_cli") else mod
    bam = str(view_dir / "sorted.bam")
    res["cli"] = {
        "flagstat": cli_mod.flagstat(bam),
        "flagstat_lines": cli_mod.flagstat(bam, split_lines=True),
        "view_c": cli_mod.view("-c", bam),
    }

    return res
