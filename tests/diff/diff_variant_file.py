"""Differential parity probe for VariantFile/VariantHeader/VariantRecord against pysam 0.24.1."""


def run_probe(mod, data_dir, work_dir):
    VariantFile = getattr(mod, "VariantFile", None) or mod._pysamx.VariantFile
    VariantHeader = getattr(mod, "VariantHeader", None) or mod._pysamx.VariantHeader

    vcf_text = (
        "##fileformat=VCFv4.2\n"
        '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=LowQual,Description="Low quality">\n'
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Freq">\n'
        '##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP">\n'
        '##INFO=<ID=TAG,Number=1,Type=String,Description="Tag">\n'
        '##INFO=<ID=CH,Number=1,Type=Character,Description="Char">\n'
        '##INFO=<ID=ARR,Number=.,Type=Integer,Description="Var arr">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        '##FORMAT=<ID=GL,Number=G,Type=Float,Description="GL">\n'
        '##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">\n'
        "##contig=<ID=chr1,length=10000>\n"
        "##contig=<ID=chr2,length=5000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "chr1\t10\trs1\tA\tG,T\t30.5\tPASS\tDP=50;AF=0.25,0.1;DB;TAG=abc;CH=x;ARR=1,2\tGT:DP:AD:GQ:GL:FT\t0|1:20:10,10,0:99:-5.0,0.0,-3.0:PASS\t./1:15:.,8,7:40:.,.,.:\t1/2:15:0,7,8:50:-1.0,-2.0,-3.0:q10\n"
        "chr1\t20\t.\tC\t.\t.\tLowQual\tDP=10\tGT:DP\t0/0:10\t./.:.\t0:5\n"
        "chr2\t50\trs2\tACGT\tA\t.\t.\tDP=5;END=53\tGT\t0|1\t0/0\t1/1\n"
    )

    vcf_path = work_dir / "probe.vcf"
    vcf_path.write_text(vcf_text, encoding="utf-8")

    def summarize(records):
        out = []
        for r in records:
            info = {}
            for k, v in r.info.items():
                if isinstance(v, tuple):
                    info[k] = [round(x, 5) if isinstance(x, float) else x for x in v]
                elif isinstance(v, float):
                    info[k] = round(v, 5)
                else:
                    info[k] = v
            samples = {}
            for name in r.samples.keys():
                s = r.samples[name]
                sd = {
                    "GT": list(s["GT"]) if s.get("GT") is not None else None,
                    "phased": s.phased,
                    "allele_indices": list(s.allele_indices),
                    "alleles": list(s.alleles) if s.alleles is not None else None,
                }
                for fk in r.format.keys():
                    if fk == "GT":
                        continue
                    fv = s.get(fk)
                    if isinstance(fv, tuple):
                        sd[fk] = [round(x, 5) if isinstance(x, float) else x for x in fv]
                    elif isinstance(fv, float):
                        sd[fk] = round(fv, 5)
                    else:
                        sd[fk] = fv
                samples[name] = sd
            out.append(
                {
                    "chrom": r.chrom,
                    "contig": r.contig,
                    "pos": r.pos,
                    "start": r.start,
                    "stop": r.stop,
                    "rlen": r.rlen,
                    "rid": r.rid,
                    "id": r.id,
                    "ref": r.ref,
                    "alts": list(r.alts) if r.alts is not None else None,
                    "alleles": list(r.alleles),
                    "qual": round(r.qual, 5) if r.qual is not None else None,
                    "filter": list(r.filter.keys()),
                    "info": info,
                    "format": list(r.format.keys()),
                    "samples": samples,
                }
            )
        return out

    with VariantFile(str(vcf_path), "r") as vf:
        h = vf.header
        meta = {
            "category": vf.category,
            "format": vf.format,
            "compression": vf.compression,
            "is_vcf": vf.is_vcf,
            "is_bcf": vf.is_bcf,
            "version": h.version,
            "contigs": [(c.name, c.length, c.id) for c in h.contigs.values()],
            "filters": [(f.name, f.description, f.id) for f in h.filters.values()],
            "info_dp": [h.info["DP"].name, h.info["DP"].number, h.info["DP"].type],
            "info_af": [h.info["AF"].name, h.info["AF"].number, h.info["AF"].type],
            "info_db": [h.info["DB"].name, h.info["DB"].number, h.info["DB"].type],
            "info_arr": [h.info["ARR"].name, h.info["ARR"].number, h.info["ARR"].type],
            "fmt_ad": [h.formats["AD"].name, h.formats["AD"].number, h.formats["AD"].type],
            "samples": list(h.samples),
        }
        recs = list(vf)
        hdr_copy = h.copy()

    def try_exc_type(fn):
        try:
            return repr(fn())
        except Exception as e:
            return type(e).__name__

    r0, r1, _r2 = recs
    edge = {
        "missing_flag_in": "DB" in r1.info,
        "missing_flag_idx": r1.info["DB"],
        "missing_flag_get": r1.info.get("DB"),
        "missing_af_in": "AF" in r1.info,
        "missing_af_get": r1.info.get("AF"),
        "missing_af_get_default": r1.info.get("AF", 42),
        "missing_af_idx": try_exc_type(lambda: r1.info["AF"]),
        "unknown_get": try_exc_type(lambda: r0.info.get("NOPE")),
        "unknown_idx": try_exc_type(lambda: r0.info["NOPE"]),
    }

    # Write VCF.gz and BCF and read back
    vcfgz_path = work_dir / "out.vcf.gz"
    bcf_path = work_dir / "out.bcf"
    with VariantFile(str(vcfgz_path), "wz", header=hdr_copy) as w:
        for r in recs:
            w.write(r)
    with VariantFile(str(bcf_path), "wb", header=hdr_copy) as w:
        for r in recs:
            w.write(r)

    with VariantFile(str(vcfgz_path), "r") as gz:
        gz_meta = [gz.format, gz.compression, gz.is_vcf, gz.is_bcf]
        gz_recs = summarize(list(gz))
    with VariantFile(str(bcf_path), "r") as bf:
        bcf_meta = [bf.format, bf.compression, bf.is_vcf, bf.is_bcf]
        bcf_recs = summarize(list(bf))

    # subset_samples parity
    with VariantFile(str(vcf_path), "r") as sf:
        sf.subset_samples(["S3", "S1"])
        subset_hdr_samples = list(sf.header.samples)
        subset_rec_samples = list(next(sf).samples.keys())

    # Header mutations
    hm = hdr_copy.copy()
    hm.add_line('##INFO=<ID=EXTRA,Number=1,Type=Integer,Description="Extra">')
    hm.add_sample("S4")
    hm_info_has_extra = "EXTRA" in hm.info
    hm_samples = list(hm.samples)

    return {
        "meta": meta,
        "records": summarize(recs),
        "edge": edge,
        "gz_meta": gz_meta,
        "gz_recs": gz_recs,
        "bcf_meta": bcf_meta,
        "bcf_recs": bcf_recs,
        "subset": [subset_hdr_samples, subset_rec_samples],
        "header_mut": [hm_info_has_extra, hm_samples],
    }
