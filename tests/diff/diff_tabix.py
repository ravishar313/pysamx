"""Differential parity probe for Phase 2A (TabixFile, tabix_compress, tabix_index, parsers)."""

import os


def _resolve(mod, name: str):
    return getattr(mod, name, None) or getattr(mod._pysamx, name)


def run_probe(mod, data_dir, work_dir):
    TabixFile = _resolve(mod, "TabixFile")
    tabix_compress = _resolve(mod, "tabix_compress")
    tabix_index = _resolve(mod, "tabix_index")
    asTuple = _resolve(mod, "asTuple")
    asBed = _resolve(mod, "asBed")
    asGTF = _resolve(mod, "asGTF")
    asGFF3 = _resolve(mod, "asGFF3")
    asVCF = _resolve(mod, "asVCF")

    bed_txt = (
        "#bed-header\n"
        "chr1\t10\t20\tf1\t100\t+\t10\t20\t0,0,0\t2\t5,5\t0,5\n"
        "chr1\t15\t30\tf2\t200\t-\t16\t28\t255,0,0\t1\t15\t0\n"
        "chr1\t100\t120\tf3\t300\t+\n"
        "chr2\t0\t50\tf4\n"
    )
    gtf_txt = (
        "#!gtf-header\n"
        'chr1\tsrc\texon\t11\t20\t10.5\t+\t0\tgene_id "G1"; transcript_id "T1"; exon_number "1";\n'
        'chr1\tsrc\tCDS\t15\t25\t.\t-\t2\tgene_id "G1"; transcript_id "T2";\n'
        'chr2\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "G2";\n'
    )
    gff3_txt = (
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t1\t50\t.\t+\t.\tID=g1;Name=GeneOne\n"
        "chr1\tsrc\tmRNA\t10\t40\t0.5\t+\t.\tID=m1;Parent=g1\n"
        "chr2\tsrc\texon\t5\t15\t.\t-\t0\tID=e1;Parent=m2\n"
    )
    vcf_txt = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t10\trs1\tA\tG\t30\tPASS\tDP=10\tGT:DP\t0/1:12\t1/1:8\n"
        "chr1\t25\t.\tACGT\tA\t50\tLOWQ\tDP=20\tGT\t0/0\t0/1\n"
        "chr1\t100\trs3\tT\t<DEL>\t40\tPASS\tSVTYPE=DEL;END=150\tGT\t1/1\t0/0\n"
        "chr2\t5\trs4\tC\tT\t20\tPASS\t.\tGT\t0/1\t0/0\n"
    )
    custom_txt = (
        "META_1\n"
        "META_2\n"
        "r1\t100\t110\tvalA\n"
        "r1\t120\t130\tvalB\n"
        "r2\t50\t60\tvalC\n"
    )

    out = {}

    # 1. tabix_compress + force behavior
    comp_src = work_dir / "comp.bed"
    comp_dst = work_dir / "comp.bed.gz"
    comp_src.write_text(bed_txt, encoding="ascii")
    tabix_compress(str(comp_src), str(comp_dst))
    try:
        tabix_compress(str(comp_src), str(comp_dst), force=False)
        comp_exists_err = "NO_ERROR"
    except OSError:
        comp_exists_err = "OSError"
    tabix_compress(str(comp_src), str(comp_dst), force=True)
    out["compress_exists_err"] = comp_exists_err

    # 2. BED + asTuple + asBed + lifecycle
    bed_src = work_dir / "t.bed"
    bed_src.write_text(bed_txt, encoding="ascii")
    bed_gz = tabix_index(str(bed_src), preset="bed")
    with TabixFile(bed_gz) as tbx:
        bed_rows = [
            {
                "contig": r.contig,
                "start": r.start,
                "end": r.end,
                "name": r.name,
                "score": r.score,
                "strand": r.strand,
                "thickStart": r.thickStart,
                "thickEnd": r.thickEnd,
                "itemRGB": r.itemRGB,
                "blockCount": r.blockCount,
                "blockSizes": r.blockSizes,
                "blockStarts": r.blockStarts,
                "str": str(r),
            }
            for r in tbx.fetch("chr1", 10, 15, parser=asBed())
        ]
        tup_rows = [list(t) for t in tbx.fetch(region="chr1:20-20", parser=asTuple())]
        out["bed"] = {
            "filename_type": type(tbx.filename).__name__,
            "filename_base": os.path.basename(os.fsdecode(tbx.filename)),
            "contigs": list(tbx.contigs),
            "header": list(tbx.header),
            "all": list(tbx.fetch()),
            "fetch_10_15": bed_rows,
            "region_20_20": tup_rows,
            "region_chr2": list(tbx.fetch(region="chr2")),
            "empty_range": list(tbx.fetch("chr1", 10, 10)),
            "is_open": tbx.is_open(),
            "closed": tbx.closed,
        }
    out["bed_closed_after"] = tbx.closed

    # 3. GTF + asGTF
    gtf_src = work_dir / "t.gtf"
    gtf_src.write_text(gtf_txt, encoding="ascii")
    gtf_gz = tabix_index(str(gtf_src), preset="gff")
    with TabixFile(gtf_gz) as tbx:
        rows = []
        for g in tbx.fetch("chr1", 10, 20, parser=asGTF()):
            rows.append(
                {
                    "contig": g.contig,
                    "source": g.source,
                    "feature": g.feature,
                    "start": g.start,
                    "end": g.end,
                    "strand": g.strand,
                    "frame": g.frame,
                    "gene_id": g.gene_id,
                    "transcript_id": g.transcript_id,
                    "dict": dict(sorted(g.asDict().items())),
                    "str": str(g),
                }
            )
        out["gtf"] = {"contigs": list(tbx.contigs), "header": list(tbx.header), "rows": rows}

    # 4. GFF3 + asGFF3
    gff_src = work_dir / "t.gff3"
    gff_src.write_text(gff3_txt, encoding="ascii")
    gff_gz = tabix_index(str(gff_src), preset="gff")
    with TabixFile(gff_gz) as tbx:
        rows = []
        for g in tbx.fetch("chr1", 0, 50, parser=asGFF3()):
            rows.append(
                {
                    "contig": g.contig,
                    "source": g.source,
                    "feature": g.feature,
                    "start": g.start,
                    "end": g.end,
                    "strand": g.strand,
                    "frame": g.frame,
                    "dict": dict(sorted(g.asDict().items())),
                    "str": str(g),
                }
            )
        out["gff3"] = {"contigs": list(tbx.contigs), "header": list(tbx.header), "rows": rows}

    # 5. VCF + asVCF
    vcf_src = work_dir / "t.vcf"
    vcf_src.write_text(vcf_txt, encoding="ascii")
    vcf_gz = tabix_index(str(vcf_src), preset="vcf")
    with TabixFile(vcf_gz) as tbx:
        rows = []
        for v in tbx.fetch("chr1", 0, 130, parser=asVCF()):
            rows.append(
                {
                    "contig": v.contig,
                    "pos": v.pos,
                    "id": v.id,
                    "ref": v.ref,
                    "alt": v.alt,
                    "qual": v.qual,
                    "filter": v.filter,
                    "info": v.info,
                    "format": v.format,
                    "s0": v[0],
                    "s1": v[1],
                    "str": str(v),
                }
            )
        out["vcf"] = {
            "contigs": list(tbx.contigs),
            "header": list(tbx.header),
            "rows": rows,
            "del_overlap": [v.pos for v in tbx.fetch("chr1", 26, 27, parser=asVCF())],
            "sv_overlap": [v.id for v in tbx.fetch("chr1", 120, 121, parser=asVCF())],
        }

    # 6. Custom columns
    custom_src = work_dir / "t.tsv"
    custom_src.write_text(custom_txt, encoding="ascii")
    custom_gz = tabix_index(
        str(custom_src),
        seq_col=0,
        start_col=1,
        end_col=2,
        meta_char="!",
        line_skip=2,
        zerobased=True,
    )
    with TabixFile(custom_gz) as tbx:
        out["custom"] = {
            "contigs": list(tbx.contigs),
            "header": list(tbx.header),
            "hits": [t[3] for t in tbx.fetch("r1", 105, 125, parser=asTuple())],
        }

    # 7. CSI indexing
    csi_src = work_dir / "t_csi.bed"
    csi_src.write_text(bed_txt, encoding="ascii")
    csi_gz = tabix_index(str(csi_src), preset="bed", csi=True)
    with TabixFile(csi_gz, index=f"{csi_gz}.csi") as tbx:
        out["csi"] = {
            "contigs": list(tbx.contigs),
            "hits": [r.name for r in tbx.fetch("chr1", 10, 120, parser=asBed())],
        }

    return out
