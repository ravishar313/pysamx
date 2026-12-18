"""Phase 0 differential canary: verifies oracle harness runs identically on pysam and pysamx."""


def run_probe(mod, data_dir, work_dir):
    orig = mod.get_verbosity()
    prev = mod.set_verbosity(1)
    after = mod.get_verbosity()
    mod.set_verbosity(orig)
    return {
        "cigar_constants": [
            mod.CMATCH,
            mod.CINS,
            mod.CDEL,
            mod.CREF_SKIP,
            mod.CSOFT_CLIP,
            mod.CHARD_CLIP,
            mod.CPAD,
            mod.CEQUAL,
            mod.CDIFF,
        ],
        "flag_constants": [
            mod.FPAIRED,
            mod.FPROPER_PAIR,
            mod.FUNMAP,
            mod.FMUNMAP,
            mod.FREVERSE,
            mod.FMREVERSE,
            mod.FREAD1,
            mod.FREAD2,
            mod.FSECONDARY,
            mod.FQCFAIL,
            mod.FDUP,
            mod.FSUPPLEMENTARY,
        ],
        "verbosity_roundtrip": [orig == prev, after],
    }
