"""Broad differential parity probe for tricky VCF/VCF.gz/BCF edge cases against pysam 0.24.1."""


def run_probe(mod, data_dir, work_dir):
    VariantFile = getattr(mod, "VariantFile", None) or mod._pysamx.VariantFile
    tabix_index = getattr(mod, "tabix_index", None) or mod._pysamx.tabix_index

    tricky_vcf = (
        "##fileformat=VCFv4.2\n"
        "##fileDate=20261219\n"
        "##source=pysamxDiffProbe\n"
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##INFO=<ID=NOTE,Number=1,Type=String,Description="Note">\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence">\n'
        '##INFO=<ID=RPV,Number=1,Type=Float,Description="First RPV">\n'
        '##INFO=<ID=RPV,Number=1,Type=Float,Description="Dup RPV">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##ALT=<ID=DEL,Description="Deletion">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
        "##contig=<ID=chr1,length=10000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t10\t.\tR\tA\t.\tPASS\tDP=20;NOTE=50%;CSQ=a|Mün,b;UNDECL=x;UNDECLM=u,v\tGT:DP:FT\t0/0:20:.\t0|1/2:15:PASS\n"
        "chr1\t20\trs2\tM\tC,G\t45.5\tLowQual\tDP=30;NOTE=a%3Db\tGT:DP\t./.:.\t.\n"
        "chr1\t100\t.\tA\t<DEL>\t.\tPASS\tEND=250;DP=10\tGT\t0|1\t1\n"
    )
    in_vcf = work_dir / "tricky.vcf"
    out_vcf = work_dir / "tricky_out.vcf"
    out_bcf = work_dir / "tricky_out.bcf"
    in_vcf.write_text(tricky_vcf, encoding="utf-8")

    with VariantFile(str(in_vcf), "r") as vf:
        hdr_filters = list(vf.header.filters.keys())
        hdr_str = str(vf.header)
        recs = list(vf)
        # Second argument-less fetch must rewind to first record
        recs_again = list(vf.fetch())
        try:
            list(vf.fetch("chrMissing"))
            missing_exc = "NONE"
        except Exception as e:
            missing_exc = type(e).__name__

        rec_dump = []
        for r in recs:
            rec_dump.append(
                {
                    "chrom": r.chrom,
                    "pos": r.pos,
                    "start": r.start,
                    "stop": r.stop,
                    "ref": r.ref,
                    "alts": list(r.alts) if r.alts is not None else None,
                    "str": str(r),
                    "info": {
                        k: list(v) if isinstance(v, tuple) else v
                        for k, v in r.info.items()
                    },
                    "samples": {
                        s: {
                            "GT": list(r.samples[s]["GT"])
                            if isinstance(r.samples[s]["GT"], tuple)
                            else r.samples[s]["GT"],
                            "phased": r.samples[s].phased,
                            "alleles": list(r.samples[s].alleles)
                            if r.samples[s].alleles is not None
                            else None,
                        }
                        for s in r.samples.keys()
                    },
                }
            )

        with VariantFile(str(out_vcf), "w", header=vf.header) as w:
            for r in recs:
                w.write(r)

    written_body = [
        line
        for line in out_vcf.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]

    # Indexed VCF.gz fetch + BCF roundtrip with auto-declared END on new_record
    clean_vcf = work_dir / "clean.vcf"
    clean_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=10000>\n"
        '##ALT=<ID=DEL,Description="Deletion">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tA\tG\t.\tPASS\t.\n"
        "chr1\t50\t.\tC\tT\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    gz_path = tabix_index(str(clean_vcf), preset="vcf", force=True)
    with VariantFile(gz_path, "r") as gz:
        _ = next(gz)
        gz_refetch = [r.pos for r in gz.fetch()]
        gz_region = [r.pos for r in gz.fetch("chr1", 20, 60)]

    with VariantFile(gz_path, "r") as src:
        vh = src.header.copy()
    with VariantFile(str(out_bcf), "wb", header=vh) as bw:
        nr = bw.new_record(contig="chr1", start=99, stop=250, alleles=("A", "<DEL>"))
        bw.write(nr)
    with VariantFile(str(out_bcf), "r") as br:
        bcf_rec = next(br)
        bcf_span = [bcf_rec.start, bcf_rec.stop, bcf_rec.ref, list(bcf_rec.alts)]

    # Include every real fixture, independently of the synthetic edge cases.
    # Hash complete decoded fields (not filenames or compressed bytes).
    import hashlib
    import json
    import math
    import os
    from pathlib import Path

    def normalize(value):
        if isinstance(value, float):
            return round(value, 5) if math.isfinite(value) else str(value)
        if isinstance(value, (tuple, list)):
            return [normalize(v) for v in value]
        if isinstance(value, dict):
            return {k: normalize(v) for k, v in value.items()}
        return value

    roots = {"repo": data_dir.parent}
    upstream = Path(
        os.environ.get(
            "PYSAMX_UPSTREAM_VCF",
            "/data/shared/pysamx-env/upstream-pysam-0.24.1/tests/cbcf_data",
        )
    )
    if upstream.is_dir():
        roots["upstream"] = upstream
    corpus = {}
    counts = {}
    for label, root in roots.items():
        paths = sorted(
            p
            for p in root.rglob("*")
            if p.is_file() and p.name.endswith((".vcf", ".vcf.gz", ".bcf"))
        )
        readable = records = 0
        for path in paths:
            fixture_key = label + "/" + path.relative_to(root).as_posix()
            stage = "open"
            n = 0
            digest = hashlib.sha256()
            try:
                with VariantFile(str(path)) as vf:
                    stage = "iter"
                    for r in vf:
                        info = {}
                        for key, value in dict(r.info).items():
                            entry = vf.header.info[key]
                            # BCF readers expose an all-missing Number=A value
                            # as None or (None,), and missing String elements as
                            # None or '.'. Keep allele-vector shape and compare
                            # the same VCF missing value in these representations.
                            if entry.number == "A":
                                if value is None:
                                    value = (None,)
                                if entry.type == "String":
                                    value = tuple(
                                        None if x == "." else x for x in value
                                    )
                            info[key] = value
                        row = [
                            r.chrom,
                            r.pos,
                            r.start,
                            r.stop,
                            r.id,
                            r.ref,
                            r.alts,
                            r.qual,
                            list(r.filter),
                            info,
                            {
                                name: {"values": dict(sample), "phased": sample.phased}
                                for name, sample in r.samples.items()
                            },
                        ]
                        digest.update(
                            json.dumps(
                                normalize(row), sort_keys=True, ensure_ascii=True
                            ).encode()
                        )
                        digest.update(b"\n")
                        n += 1
                corpus[fixture_key] = {"ok": True, "n": n, "sha256": digest.hexdigest()}
                readable += 1
            except Exception:
                corpus[fixture_key] = {"ok": False, "stage": stage, "n": n}
            records += n
        counts[label] = {
            "fixtures": len(paths),
            "readable_fixtures": readable,
            "error_fixtures": len(paths) - readable,
            "records": records,
        }

    return {
        "corpus": corpus,
        "corpus_summary": counts,
        "corpus_normalizations": [
            "Number=A missing INFO: None/(None,) and String '.'/None"
        ],
        "hdr_filters": hdr_filters,
        "hdr_has_pass": "PASS" in hdr_filters,
        "hdr_order_filedate_before_contig": hdr_str.find("##fileDate")
        < hdr_str.find("##contig"),
        "n_recs": len(recs),
        "n_recs_again": len(recs_again),
        "missing_exc": missing_exc,
        "rec_dump": rec_dump,
        "written_body": written_body,
        "gz_refetch": gz_refetch,
        "gz_region": gz_region,
        "bcf_span": bcf_span,
    }
