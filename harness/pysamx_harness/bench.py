"""Head-to-head benchmarking harness comparing pysam 0.24.1 (Docker oracle) vs native pysamx.

Usage:
    PYTHONPATH=harness python -m pysamx_harness.bench
    PYTHONPATH=harness python -m pysamx_harness.bench --quick
    PYTHONPATH=harness python -m pysamx_harness.bench --runs 5 --warmup 1 --cpuset 40-47
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
LOCK_PATH = REPO_ROOT / "reference" / "lock.json"
DEFAULT_LARGE_DATA = (
    Path(r"C:\large")
    if sys.platform == "win32"
    else Path("/data/shared/samx-data/large")
)
DEFAULT_SMALL_DATA = REPO_ROOT / "tests" / "data" / "small"
DEFAULT_FT314_PYTHON = Path("/data/shared/pysamx-env/venv/ft314/bin/python")
DEFAULT_CPUSET = "40-47"

# Track A benchmark definitions (order preserved in scoreboard).
TRACK_A_NAMES: tuple[str, ...] = (
    "bam_scan_bare",
    "bam_scan_fields",
    "bam_scan_full",
    "tabix_fetch_100win",
    "vcf_scan",
    "bcf_scan",
    "bam_scan_tags",
    "bam_fetch_100win",
    "bam_write_500k",
    "cram_scan_500k",
    "pileup_10kb_nobaq",
    "pileup_10kb_baq",
    "count_coverage_100kb",
    "faidx_10k_windows",
    "fastx_500k_gz",
    "cli_flagstat_2m",
    "import_time",
)

# Worker script executed identically inside Docker (pysam 0.24.1) and natively (pysamx).
_WORKER_SCRIPT = textwrap.dedent(
    r"""
    import json
    import hashlib
    import os
    import random
    import subprocess
    import sys
    import time
    from pathlib import Path
    try:
        import resource
    except ImportError:
        resource = None

    spec = json.loads(os.environ["PYSAMX_BENCH_SPEC"])
    target = spec["target"]
    bench = spec["bench"]
    data_dir = Path(spec["data_dir"])
    synth_dir = Path(spec["synth_dir"]) if spec.get("synth_dir") else data_dir
    work_dir = Path(spec["work_dir"])
    warmup = int(spec["warmup"])
    runs = int(spec["runs"])
    threads_arg = spec["threads_arg"]  # None for default, int (e.g. 1) for explicit
    params = spec["params"]

    if target == "pysamx":
        import pysamx as mod
    else:
        import pysam as mod

    def peak_rss_mib() -> float:
        if sys.platform == "win32":
            import ctypes
            class _PMC(ctypes.Structure):
                _fields_ = [
                    ("cb", ctypes.c_ulong),
                    ("PageFaultCount", ctypes.c_ulong),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]
            k32 = ctypes.windll.kernel32
            psapi = ctypes.windll.psapi
            k32.GetCurrentProcess.restype = ctypes.c_void_p
            psapi.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
            psapi.GetProcessMemoryInfo.restype = ctypes.c_int
            pmc = _PMC()
            pmc.cb = ctypes.sizeof(_PMC)
            h = k32.GetCurrentProcess()
            if psapi.GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb):
                assert pmc.PeakWorkingSetSize > 0, "Zero RSS is invalid"
                return (pmc.PeakWorkingSetSize + child_peak_bytes) / (1024.0 * 1024.0)
            raise OSError("GetProcessMemoryInfo failed; RSS is unavailable")
        if sys.platform.startswith("linux"):
            # ru_maxrss retains the parent's pre-exec peak on Linux; VmHWM
            # belongs to this executable's lifetime and has no inherited floor.
            with open("/proc/self/status", encoding="ascii") as status:
                rss = next(int(line.split()[1]) for line in status if line.startswith("VmHWM:"))
            if bench == "cli_flagstat_2m":
                # Report the sum of worker and external samx peaks, as on other
                # platforms (not a claim of simultaneous process-tree usage).
                # Child rusage also retains a Python floor: sample the child's
                # own post-exec high-water mark instead.
                rss += child_peak_kib
            return rss / 1024.0
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if bench == "cli_flagstat_2m":
            rss += resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        # Linux reports KiB; macOS reports bytes.
        if sys.platform == "darwin":
            return rss / (1024.0 * 1024.0)
        return rss / 1024.0

    child_peak_bytes = 0
    if sys.platform == "win32":
        import ctypes
        class _TrackedPopen(subprocess.Popen):
            def wait(self, *args, **kwargs):
                global child_peak_bytes
                result = super().wait(*args, **kwargs)
                # PROCESS_MEMORY_COUNTERS is two DWORDs followed by eight SIZE_Ts.
                class Counters(ctypes.Structure):
                    _fields_ = [("cb", ctypes.c_ulong), ("faults", ctypes.c_ulong),
                                ("peak", ctypes.c_size_t), ("rest", ctypes.c_size_t * 7)]
                info = Counters(); info.cb = ctypes.sizeof(info)
                api = ctypes.windll.psapi.GetProcessMemoryInfo
                api.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
                api.restype = ctypes.c_int
                if not api(int(self._handle), ctypes.byref(info), info.cb) or not info.peak:
                    raise OSError("Cannot measure subprocess peak RSS")
                child_peak_bytes = max(child_peak_bytes, info.peak)
                return result
        subprocess.Popen = _TrackedPopen

    child_peak_kib = 0
    if sys.platform.startswith("linux") and bench == "cli_flagstat_2m":
        import threading
        class _LinuxTrackedPopen(subprocess.Popen):
            def __init__(self, *args, **kwargs):
                super().__init__(*args, **kwargs)
                # Popen returns after exec's close-on-exec handshake, so this
                # never samples the forked Python image before exec.
                self._rss_done = threading.Event()
                self._rss_peak = 0
                self._sample_rss()
                self._rss_thread = threading.Thread(target=self._track_rss, daemon=True)
                self._rss_thread.start()

            def _sample_rss(self):
                try:
                    with open(f"/proc/{self.pid}/status", encoding="ascii") as status:
                        for line in status:
                            if line.startswith("VmHWM:"):
                                self._rss_peak = max(self._rss_peak, int(line.split()[1]))
                                break
                except (FileNotFoundError, ProcessLookupError):
                    pass

            def _track_rss(self):
                while not self._rss_done.wait(0.001):
                    self._sample_rss()

            def wait(self, *args, **kwargs):
                global child_peak_kib
                result = super().wait(*args, **kwargs)
                self._rss_done.set()
                self._rss_thread.join()
                if not self._rss_peak:
                    raise RuntimeError("Child exited before its Linux VmHWM could be measured")
                child_peak_kib = max(child_peak_kib, self._rss_peak)
                return result
        subprocess.Popen = _LinuxTrackedPopen

    def digest_row(digest, row):
        digest.update(json.dumps(row, sort_keys=True, separators=(",", ":"), default=list).encode())
        digest.update(b"\n")

    def af_kwargs() -> dict:
        kw = {}
        if threads_arg is not None:
            kw["threads"] = int(threads_arg)
        return kw

    def make_windows(contig: str, start0: int, n_win: int, win_len: int, step: int) -> list[tuple[str, int, int]]:
        return [(contig, start0 + i * step, start0 + i * step + win_len) for i in range(n_win)]

    def run_once() -> int:
        if bench == "bam_scan_bare":
            path = str(data_dir / params["bam"])
            limit = int(params["limit"])
            n = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                for _ in f:
                    n += 1
                    if limit and n >= limit:
                        break
            return n

        if bench == "bam_scan_fields":
            path = str(data_dir / params["bam"])
            limit = int(params["limit"])
            acc = 0xCBF29CE484222325
            n = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                for r in f:
                    qname = r.query_name or ""
                    acc = ((acc ^ (len(qname) + 1)) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
                    acc = ((acc ^ ((r.reference_id + 2) << 40) ^ ((r.reference_start + 2) << 16) ^ (r.flag << 8) ^ r.mapping_quality) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
                    n += 1
                    if limit and n >= limit:
                        break
            return f"{n}:{acc:016x}"

        if bench == "bam_scan_full":
            path = str(data_dir / params["bam"])
            limit = int(params["limit"])
            acc = 0xCBF29CE484222325
            n = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                for r in f:
                    qname = r.query_name or ""
                    seq = r.query_sequence or ""
                    quals = r.query_qualities
                    cig = r.cigartuples or ()
                    tags = r.get_tags()
                    qsum = quals[0] + quals[-1] if quals else 0
                    csum = cig[0][0] + cig[0][1] if cig else 0
                    acc = ((acc ^ len(qname) ^ (len(seq) << 8) ^ (qsum << 16) ^ (csum << 24) ^ (len(tags) << 40) ^ r.reference_start ^ r.flag ^ r.mapping_quality) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
                    n += 1
                    if limit and n >= limit:
                        break
            return f"{n}:{acc:016x}"

        if bench == "tabix_fetch_100win":
            tbx_root = synth_dir if params.get("tabix_synth") else data_dir
            acc = 0xCBF29CE484222325
            n = 0
            with mod.TabixFile(str(tbx_root / params["tabix"])) as f:
                contig = f.contigs[0]
                for i in range(100):
                    for row in f.fetch(contig, i * 1000, i * 1000 + 2500):
                        s = str(row)
                        acc = ((acc ^ len(s) ^ (ord(s[-1]) if s else 0)) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
                        n += 1
            return f"{n}:{acc:016x}"

        if bench == "bcf_scan":
            digest = hashlib.sha256()
            n = 0
            with mod.VariantFile(str(synth_dir / params["bcf"])) as f:
                for r in f:
                    digest_row(digest, [r.chrom, r.pos, r.ref, r.alts,
                                        r.info["DP"], r.samples[0]["GT"]])
                    n += 1
            return f"{n}:{digest.hexdigest()}"

        if bench == "vcf_scan":
            vcf_root = synth_dir if params.get("vcf_synth") else data_dir
            acc = 0xCBF29CE484222325
            n = 0
            with mod.VariantFile(str(vcf_root / params["vcf"])) as f:
                for r in f:
                    dp = r.info.get("DP") or 0
                    gts = sum((a or 0) for s in r.samples.values() for a in (s.get("GT") or ()))
                    acc = ((acc ^ (r.pos << 16) ^ (len(r.ref) << 8) ^ len(r.alts or ()) ^ (int(dp) << 4) ^ gts) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
                    n += 1
            return f"{n}:{acc:016x}"

        if bench == "multi_region_bed":
            seen = set()
            with open(data_dir / params["bed"]) as fh:
                regions = [line.split()[:3] for line in fh if line.strip() and not line.startswith(("#", "track", "browser"))]
            if params.get("max_regions"):
                regions = regions[:params["max_regions"]]
            with mod.AlignmentFile(str(data_dir / params["indexed_bam"]), "rb", threads=1) as f:
                for c, start, stop in regions:
                    for r in f.fetch(c, int(start), int(stop)):
                        seen.add((r.reference_id, r.reference_start, r.flag, r.query_name))
            return len(seen)

        if bench == "bam_scan_tags":
            path = str(data_dir / params["bam"])
            limit = int(params["limit"])
            n = 0
            hits = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                for r in f:
                    try:
                        _ = r.get_tag("NM")
                        hits += 1
                    except KeyError:
                        pass
                    if r.has_tag("MD"):
                        hits += 1
                    n += 1
                    if limit and n >= limit:
                        break
            return n + (hits & 1)

        if bench == "bam_fetch_100win":
            path = str(data_dir / params["indexed_bam"])
            contig = params["contig"]
            wins = make_windows(contig, int(params["start0"]), int(params["n_win"]), int(params["win_len"]), int(params["step"]))
            total = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                for c, s, e in wins:
                    for _ in f.fetch(c, s, e):
                        total += 1
            return total

        if bench == "bam_write_500k":
            src_path = str(data_dir / params["bam"])
            out_path = str(work_dir / f"write_out_{target}.bam")
            limit = int(params["limit"])
            n = 0
            kw = af_kwargs()
            with mod.AlignmentFile(src_path, "rb", **kw) as src:
                with mod.AlignmentFile(out_path, "wb", template=src, **kw) as dst:
                    for r in src:
                        dst.write(r)
                        n += 1
                        if limit and n >= limit:
                            break
            return n

        if bench == "cram_scan_500k":
            path = str(data_dir / params["cram"])
            limit = int(params["limit"])
            kw = af_kwargs()
            if params.get("cram_ref"):
                kw["reference_filename"] = str(data_dir / params["cram_ref"])
            n = 0
            with mod.AlignmentFile(path, "rc", **kw) as f:
                for _ in f:
                    n += 1
                    if limit and n >= limit:
                        break
            return n

        if bench in ("pileup_10kb_nobaq", "pileup_10kb_baq"):
            path = str(data_dir / params["indexed_bam"])
            contig = params["contig"]
            start = int(params["start0"])
            stop = start + int(params["pileup_len"])
            do_baq = bench == "pileup_10kb_baq"
            fa_path = str(data_dir / params["fasta"]) if do_baq and params.get("fasta") else None
            cols = 0
            depth_sum = 0
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                if fa_path is not None:
                    with mod.FastaFile(fa_path) as fa:
                        for col in f.pileup(
                            contig,
                            start,
                            stop,
                            truncate=True,
                            stepper="samtools",
                            fastafile=fa,
                            compute_baq=True,
                        ):
                            cols += 1
                            depth_sum += col.nsegments
                else:
                    for col in f.pileup(
                        contig,
                        start,
                        stop,
                        truncate=True,
                        stepper="samtools",
                        compute_baq=False,
                    ):
                        cols += 1
                        depth_sum += col.nsegments
            return cols + (depth_sum & 1)

        if bench == "count_coverage_100kb":
            path = str(data_dir / params["indexed_bam"])
            contig = params["contig"]
            start = int(params["start0"])
            stop = start + int(params["cov_len"])
            with mod.AlignmentFile(path, "rb", **af_kwargs()) as f:
                a, c, g, t = f.count_coverage(contig, start, stop)
            return int(sum(a) + sum(c) + sum(g) + sum(t))

        if bench == "faidx_10k_windows":
            fa_path = str(data_dir / params["fasta"])
            n_win = int(params["n_fa_win"])
            win_len = int(params["fa_win_len"])
            rng = random.Random(42)
            with mod.FastaFile(fa_path) as fa:
                refs = list(zip(fa.references, fa.lengths))
                valid = [(r, ln) for r, ln in refs if ln > win_len]
                if not valid:
                    valid = refs
                coords = []
                for _ in range(n_win):
                    r, ln = rng.choice(valid)
                    if ln > win_len:
                        s = rng.randint(0, ln - win_len)
                        coords.append((r, s, s + win_len))
                    else:
                        coords.append((r, 0, ln))
                total_len = 0
                for r, s, e in coords:
                    total_len += len(fa.fetch(r, s, e))
            return total_len

        if bench == "fastx_500k_gz":
            fq_path = str(data_dir / params["fastx"])
            limit = int(params["limit"])
            n = 0
            bp = 0
            with mod.FastxFile(fq_path) as fx:
                for rec in fx:
                    bp += len(rec.sequence)
                    n += 1
                    if limit and n >= limit:
                        break
            return n + (bp & 1)

        if bench == "cli_flagstat_2m":
            path = str(data_dir / params["flagstat_bam"])
            args = []
            if threads_arg is not None:
                args.extend(["-@", str(int(threads_arg))])
            args.append(path)
            out = mod.flagstat(*args)
            return len(out) if out is not None else 0

        if bench == "import_time":
            mod_name = "pysamx" if target == "pysamx" else "pysam"
            cmd = [sys.executable, "-c", f"import time; t0=time.perf_counter(); import {mod_name}; print(time.perf_counter()-t0)"]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
            return int(float(proc.stdout.strip()) * 1e9)

        raise ValueError(f"Unknown benchmark: {bench}")

    # Cold import timing uses fresh subprocess per sample (reported directly in seconds).
    if bench == "import_time":
        mod_name = "pysamx" if target == "pysamx" else "pysam"
        code = f"import time; t0=time.perf_counter(); import {mod_name}; print(time.perf_counter()-t0)"
        for _ in range(warmup):
            subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
        times = []
        for _ in range(runs):
            p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
            times.append(float(p.stdout.strip()))
        # Measure RSS of a clean import subprocess too.
        if sys.platform == "win32":
            rss_code = (
                f"import ctypes, {mod_name}\n"
                "class P(ctypes.Structure):\n"
                "    _fields_=[('cb',ctypes.c_ulong),('a',ctypes.c_ulong),('peak',ctypes.c_size_t),"
                "('b',ctypes.c_size_t),('c',ctypes.c_size_t),('d',ctypes.c_size_t),"
                "('e',ctypes.c_size_t),('f',ctypes.c_size_t),('g',ctypes.c_size_t),('h',ctypes.c_size_t)]\n"
                "k32=ctypes.windll.kernel32; psapi=ctypes.windll.psapi\n"
                "k32.GetCurrentProcess.restype=ctypes.c_void_p\n"
                "psapi.GetProcessMemoryInfo.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_ulong]\n"
                "p=P(); p.cb=ctypes.sizeof(P)\n"
                "assert psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(p), p.cb) and p.peak > 0\n"
                "print(p.peak/(1024*1024))\n"
            )
        elif sys.platform.startswith("linux"):
            rss_code = (
                f"import {mod_name}; "
                "print(next(int(s.split()[1]) for s in open('/proc/self/status') "
                "if s.startswith('VmHWM:'))/1024)"
            )
        else:
            rss_code = (
                f"import resource, sys, {mod_name}; "
                "r=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss; "
                "print(r/(1024*1024) if sys.platform=='darwin' else r/1024)"
            )
        rp = subprocess.run([sys.executable, "-c", rss_code], capture_output=True, text=True, check=True)
        print(json.dumps({"samples_s": times, "maxrss_mib": float(rp.stdout.strip()), "checksum": len(times)}))
    else:
        for _ in range(warmup):
            run_once()
        times = []
        checksum = 0
        for _ in range(runs):
            t0 = time.perf_counter()
            checksum = run_once()
            times.append(time.perf_counter() - t0)
        payload = {"samples_s": times, "maxrss_mib": peak_rss_mib(), "checksum": checksum}
        if sys.platform.startswith("linux") and bench == "cli_flagstat_2m":
            payload["child_maxrss_mib"] = child_peak_kib / 1024.0
        print(json.dumps(payload))
    """
)


def reference_image() -> str:
    data = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    return str(data["image"])


def _cpuset_available(cpuset: str | None) -> bool:
    """Return True if `taskset` is present and all requested CPUs appear online."""
    if not cpuset or shutil.which("taskset") is None:
        return False
    try:
        needed: set[int] = set()
        for part in cpuset.split(","):
            part = part.strip()
            if not part:
                continue
            if "-" in part:
                lo_s, hi_s = part.split("-", 1)
                needed.update(range(int(lo_s), int(hi_s) + 1))
            else:
                needed.add(int(part))
        if not needed:
            return False
        cpu_count = os.cpu_count() or 0
        return max(needed) < cpu_count
    except ValueError:
        return False


def _docker_available() -> bool:
    if shutil.which("docker") is None:
        return False
    try:
        img = reference_image()
        proc = subprocess.run(
            ["docker", "image", "inspect", img],
            capture_output=True,
            text=True,
            check=False,
            timeout=15,
        )
        return proc.returncode == 0
    except Exception:
        return False


def _stats(samples: list[float]) -> dict[str, Any]:
    if not samples:
        return {"median": None, "iqr": None, "min": None, "max": None, "samples": []}
    ordered = sorted(samples)
    med = statistics.median(ordered)
    if len(ordered) >= 2:
        qs = statistics.quantiles(ordered, n=4, method="inclusive")
        iqr = qs[2] - qs[0]
    else:
        iqr = 0.0
    return {
        "median": round(med, 6),
        "iqr": round(iqr, 6),
        "min": round(ordered[0], 6),
        "max": round(ordered[-1], 6),
        "samples": [round(x, 6) for x in samples],
    }


def _detect_dataset(override_dir: Path | None, quick: bool) -> dict[str, Any]:
    """Select large benchmark datasets or fall back cleanly to tests/data/small."""
    if override_dir is not None:
        d = override_dir.resolve()
        tier = "custom" if d != DEFAULT_LARGE_DATA else "large"
    elif (
        DEFAULT_LARGE_DATA.is_dir() and (DEFAULT_LARGE_DATA / "chr20_2M.bam").is_file()
    ):
        d = DEFAULT_LARGE_DATA
        tier = "large"
    else:
        d = DEFAULT_SMALL_DATA.resolve()
        tier = "small_fallback"

    if tier in ("large", "custom") and (d / "chr20_2M.bam").is_file():
        bam_name = "chr20_2M.bam"
        indexed_bam = "HG002.GRCh38.300x_chr20.bam"
        if not (d / indexed_bam).is_file():
            indexed_bam = bam_name
        cram_name = (
            "chr20_2M.embed.cram" if (d / "chr20_2M.embed.cram").is_file() else None
        )
        fasta_name = (
            "GRCh38_full_analysis_set_plus_decoy_hla.fa"
            if (d / "GRCh38_full_analysis_set_plus_decoy_hla.fa").is_file()
            else ("chr20.fa" if (d / "chr20.fa").is_file() else None)
        )
        fastx_name = "chr20_2M_1.fq.gz" if (d / "chr20_2M_1.fq.gz").is_file() else None
        bed_name = (
            "chr20_amplicons.bed" if (d / "chr20_amplicons.bed").is_file() else None
        )
        flagstat_bam = (
            "chr20_2M.chunk0.bam"
            if quick and (d / "chr20_2M.chunk0.bam").is_file()
            else bam_name
        )
        # Pick a well-covered chr20 start coordinate from the amplicons BED if present.
        contig = "chr20"
        start0 = 30_000_000
        if bed_name is not None:
            try:
                first = (
                    (d / bed_name)
                    .read_text(encoding="utf-8")
                    .splitlines()[0]
                    .split("\t")
                )
                contig = first[0]
                start0 = int(first[1])
            except Exception:
                pass
        return {
            "tier": tier,
            "data_dir": str(d),
            "bam": bam_name,
            "indexed_bam": indexed_bam,
            "flagstat_bam": flagstat_bam,
            "cram": cram_name,
            "cram_ref": None,  # embedded reference
            "fasta": fasta_name,
            "fastx": fastx_name,
            "bed": bed_name,
            "contig": contig,
            "start0": start0,
            "limit": 200_000 if quick else 0,
            "write_limit": 50_000 if quick else 500_000,
            "cram_limit": 50_000 if quick else 500_000,
            "fastx_limit": 50_000 if quick else 500_000,
            "n_win": 20 if quick else 100,
            "win_len": 10_000,
            "step": 20_000,
            "pileup_len": 1_000 if quick else 10_000,
            "cov_len": 10_000 if quick else 100_000,
            "n_fa_win": 1_000 if quick else 10_000,
            "fa_win_len": 250,
        }

    # Small fallback dataset (tests/data/small)
    return {
        "tier": "small_fallback",
        "data_dir": str(d),
        "bam": "mpileup/small.bam",
        "indexed_bam": "mpileup/small.bam",
        "flagstat_bam": "mpileup/small.bam",
        "cram": "cramr/ce#sorted.cram"
        if (d / "cramr/ce#sorted.cram").is_file()
        else None,
        "cram_ref": "cramr/ce.fa" if (d / "cramr/ce.fa").is_file() else None,
        "fasta": "mpileup/mpileup.ref.fa",
        "fastx": "fastq/longreads.fq.gz"
        if (d / "fastq/longreads.fq.gz").is_file()
        else None,
        "bed": None,
        "contig": "1",
        "start0": 0,
        "limit": 0,
        "write_limit": 0,
        "cram_limit": 0,
        "fastx_limit": 0,
        "n_win": 5,
        "win_len": 200,
        "step": 200,
        "pileup_len": 500,
        "cov_len": 500,
        "n_fa_win": 200 if quick else 1_000,
        "fa_win_len": 50,
    }


def _params_for_bench(bench: str, ds: dict[str, Any]) -> dict[str, Any]:
    p = {
        "bam": ds["bam"],
        "indexed_bam": ds["indexed_bam"],
        "flagstat_bam": ds["flagstat_bam"],
        "bed": ds.get("bed"),
        "max_regions": ds.get("max_regions", 0),
        "tabix": ds.get("tabix"),
        "tabix_synth": ds.get("tabix_synth", False),
        "bcf": ds.get("bcf"),
        "vcf": ds.get("vcf"),
        "vcf_synth": ds.get("vcf_synth", False),
        "cram": ds["cram"],
        "cram_ref": ds["cram_ref"],
        "fasta": ds["fasta"],
        "fastx": ds["fastx"],
        "contig": ds["contig"],
        "start0": ds["start0"],
        "limit": ds["limit"],
        "n_win": ds["n_win"],
        "win_len": ds["win_len"],
        "step": ds["step"],
        "pileup_len": ds["pileup_len"],
        "cov_len": ds["cov_len"],
        "n_fa_win": ds["n_fa_win"],
        "fa_win_len": ds["fa_win_len"],
    }
    if bench == "bam_scan_full":
        p["limit"] = 50_000 if ds.get("quick") else 500_000
    elif bench == "bam_write_500k":
        p["limit"] = ds["write_limit"]
    elif bench == "cram_scan_500k":
        p["limit"] = ds["cram_limit"]
    elif bench == "fastx_500k_gz":
        p["limit"] = ds["fastx_limit"]
    return p


def _run_worker(
    target: str,
    bench: str,
    ds: dict[str, Any],
    threads_arg: int | None,
    warmup: int,
    runs: int,
    cpuset: str | None,
    use_taskset: bool,
    docker_img: str | None,
    oracle_python: Path | None = None,
    timeout_s: int = 600,
) -> dict[str, Any]:
    """Execute one benchmark in an isolated process (Docker or native python for pysam)."""
    with tempfile.TemporaryDirectory(prefix=f"pysamx_bench_{target}_{bench}_") as td:
        if sys.platform != "win32":
            os.chmod(td, 0o777)
        use_docker = target == "pysam" and oracle_python is None
        spec = {
            "target": target,
            "bench": bench,
            "data_dir": "/data" if use_docker else ds["data_dir"],
            "synth_dir": "/synth"
            if (use_docker and ds.get("synth_dir"))
            else ds.get("synth_dir"),
            "work_dir": "/work" if use_docker else td,
            "warmup": warmup,
            "runs": runs,
            "threads_arg": threads_arg,
            "params": _params_for_bench(bench, ds),
        }
        spec_json = json.dumps(spec)

        if use_docker:
            assert docker_img is not None
            cmd: list[str] = ["docker", "run", "--rm"]
            if use_taskset and cpuset:
                cmd.extend(["--cpuset-cpus", cpuset])
            if ds.get("synth_dir"):
                cmd.extend(["-v", f"{ds['synth_dir']}:/synth:ro"])
            cmd.extend(
                [
                    "-v",
                    f"{ds['data_dir']}:/data:ro",
                    "-v",
                    f"{td}:/work",
                    "-w",
                    "/work",
                    "-e",
                    f"PYSAMX_BENCH_SPEC={spec_json}",
                    docker_img,
                    "python",
                    "-c",
                    _WORKER_SCRIPT,
                ]
            )
            env = None
        else:
            py_exe = (
                str(oracle_python)
                if (target == "pysam" and oracle_python is not None)
                else sys.executable
            )
            cmd = []
            if use_taskset and cpuset:
                cmd.extend(["taskset", "-c", cpuset])
            cmd.extend([py_exe, "-c", _WORKER_SCRIPT])
            env = os.environ.copy()
            env["PYSAMX_BENCH_SPEC"] = spec_json

        proc = subprocess.run(
            cmd,
            env=env,
            capture_output=True,
            text=True,
            check=False,
            timeout=timeout_s,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"{target} {bench} (threads={threads_arg}) exited {proc.returncode}:\n"
                f"STDOUT: {proc.stdout[-800:]}\nSTDERR: {proc.stderr[-800:]}"
            )
        lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        if not lines:
            raise RuntimeError(
                f"{target} {bench} produced no stdout; stderr={proc.stderr[-500:]}"
            )
        payload = json.loads(lines[-1])
        if float(payload["maxrss_mib"]) <= 0:
            raise RuntimeError(f"{target} {bench}: invalid zero RSS")
        result = {
            "timing": _stats(payload["samples_s"]),
            "maxrss_mib": round(float(payload["maxrss_mib"]), 2),
            "checksum": payload.get("checksum"),
        }
        if "child_maxrss_mib" in payload:
            result["child_maxrss_mib"] = round(float(payload["child_maxrss_mib"]), 2)
        return result


def _check_missing_dataset_file(bench: str, ds: dict[str, Any]) -> str | None:
    if bench == "tabix_fetch_100win" and not ds.get("tabix"):
        return "Indexed BED/VCF dataset not available"
    if bench == "bcf_scan" and not ds.get("bcf"):
        return "Synthetic BCF dataset not available"
    if bench == "vcf_scan" and not ds.get("vcf"):
        return "VCF.gz/BCF dataset not available"
    if bench == "cram_scan_500k" and not ds.get("cram"):
        return "CRAM dataset not available"
    if bench == "pileup_10kb_baq" and not ds.get("fasta"):
        return "FASTA dataset not available"
    if bench == "faidx_10k_windows" and not ds.get("fasta"):
        return "FASTA dataset not available"
    if bench == "fastx_500k_gz" and not ds.get("fastx"):
        return "FASTQ dataset not available"
    return None


def _run_track_b(
    ds: dict[str, Any],
    warmup: int,
    runs: int,
    cpuset: str | None,
    use_taskset: bool,
    quick: bool,
    ft314_python: Path | None = None,
    only_filters: list[str] | None = None,
    oracle_python: Path | None = None,
    docker_img: str | None = None,
) -> dict[str, Any]:
    """Run Track B fast-path benchmarks (auto-skipped if not yet exposed by pysamx)."""
    import pysamx

    results: dict[str, Any] = {}
    data_dir = Path(ds["data_dir"])

    wanted = lambda name: not only_filters or any(f in name for f in only_filters)

    # 1. Filtered scan (mapq >= 30, primary only — streaming Rust predicate vs Python loop)
    if wanted("filtered_scan") and hasattr(pysamx, "AlignmentFile"):
        bam_path = str(data_dir / ds["bam"])
        code = textwrap.dedent(
            f"""
            import json, time, pysamx
            path = {bam_path!r}
            def fast():
                n = 0
                with pysamx.AlignmentFile(path, "rb", threads=1) as f:
                    for _ in f.fetch(until_eof=True, min_mapq=30, exclude_flags=0x900):
                        n += 1
                return n
            def slow():
                n = 0
                with pysamx.AlignmentFile(path, "rb", threads=1) as f:
                    for r in f:
                        if r.mapping_quality >= 30 and (r.flag & 0x900) == 0:
                            n += 1
                return n
            for _ in range({warmup}):
                fast(); slow()
            tf, ts = [], []
            for i in range({runs}):
                order = ((fast, tf), (slow, ts)) if i % 2 == 0 else ((slow, ts), (fast, tf))
                for fn, times in order:
                    t0 = time.perf_counter(); n = fn(); times.append(time.perf_counter() - t0)
                    if fn is fast: nf = n
                    else: ns = n
            print(json.dumps({{"fast": tf, "baseline": ts, "n_fast": nf, "n_baseline": ns}}))
            """
        )
        results["filtered_scan"] = _run_track_b_subprocess(code, cpuset, use_taskset)
    else:
        results["filtered_scan"] = {
            "status": "skipped",
            "reason": "fetch_filtered_file not present",
        }

    # 2. BAM -> Polars DataFrame (fetch_arrow_file vs Python loop)
    if wanted("bam_to_polars") and hasattr(pysamx, "fetch_arrow_file"):
        bam_path = str(data_dir / ds["indexed_bam"])
        contig, start0 = ds["contig"], int(ds["start0"])
        stop0 = start0 + (10_000 if quick else 100_000)
        code = textwrap.dedent(
            f"""
            import json, time, pysamx
            import polars as pl
            path = {bam_path!r}
            def fast():
                stream = pysamx.fetch_arrow_file(
                    path,
                    contig={contig!r},
                    start={start0},
                    stop={stop0},
                    columns=["qname", "pos", "mapq", "flag"], threads=1,
                )
                return pl.DataFrame(stream).height
            def slow():
                qnames, pos, mapq, flags = [], [], [], []
                with pysamx.AlignmentFile(path, "rb", threads=1) as f:
                    for r in f.fetch({contig!r}, {start0}, {stop0}):
                        qnames.append(r.query_name)
                        pos.append(r.reference_start)
                        mapq.append(r.mapping_quality)
                        flags.append(r.flag)
                return pl.DataFrame({{"qname": qnames, "pos": pos, "mapq": mapq, "flag": flags}}).height
            for _ in range({warmup}):
                fast(); slow()
            tf, ts = [], []
            for i in range({runs}):
                order = ((fast, tf), (slow, ts)) if i % 2 == 0 else ((slow, ts), (fast, tf))
                for fn, times in order:
                    t0 = time.perf_counter(); n = fn(); times.append(time.perf_counter() - t0)
                    if fn is fast: nf = n
                    else: ns = n
            print(json.dumps({{"fast": tf, "baseline": ts, "n_fast": nf, "n_baseline": ns}}))
            """
        )
        results["bam_to_polars"] = _run_track_b_subprocess(code, cpuset, use_taskset)
    else:
        results["bam_to_polars"] = {
            "status": "skipped",
            "reason": "fetch_arrow_file not present",
        }

    # 3. 4-base coverage matrix (count_coverage_numpy_file vs count_coverage)
    if wanted("coverage_numpy") and hasattr(pysamx, "count_coverage_numpy_file"):
        bam_path = str(data_dir / ds["indexed_bam"])
        contig, start0 = ds["contig"], int(ds["start0"])
        stop0 = start0 + int(ds["cov_len"])
        code = textwrap.dedent(
            f"""
            import json, time, pysamx
            path = {bam_path!r}
            def fast():
                mat = pysamx.count_coverage_numpy_file(path, {contig!r}, {start0}, {stop0}, threads=1)
                return int(mat.sum())
            def slow():
                with pysamx.AlignmentFile(path, "rb", threads=1) as f:
                    a, c, g, t = f.count_coverage({contig!r}, {start0}, {stop0})
                return int(sum(a) + sum(c) + sum(g) + sum(t))
            for _ in range({warmup}):
                fast(); slow()
            tf, ts = [], []
            for i in range({runs}):
                order = ((fast, tf), (slow, ts)) if i % 2 == 0 else ((slow, ts), (fast, tf))
                for fn, times in order:
                    t0 = time.perf_counter(); n = fn(); times.append(time.perf_counter() - t0)
                    if fn is fast: nf = n
                    else: ns = n
            print(json.dumps({{"fast": tf, "baseline": ts, "n_fast": nf, "n_baseline": ns}}))
            """
        )
        results["coverage_numpy"] = _run_track_b_subprocess(code, cpuset, use_taskset)
    else:
        results["coverage_numpy"] = {
            "status": "skipped",
            "reason": "count_coverage_numpy_file not present",
        }

    # 4. Multi-region BED query (chr20_amplicons.bed)
    if (
        wanted("multi_region_bed")
        and hasattr(pysamx, "fetch_regions_file")
        and ds.get("bed")
    ):
        bam_path = str(data_dir / ds["indexed_bam"])
        bed_path = str(data_dir / ds["bed"])
        max_regions = 50 if quick else 500
        code = textwrap.dedent(
            f"""
            import json, time, pysamx
            bam_path = {bam_path!r}
            bed_path = {bed_path!r}
            regions = []
            with open(bed_path) as fh:
                for line in fh:
                    if not line.strip() or line.startswith(("#", "track", "browser")):
                        continue
                    parts = line.split()
                    regions.append((parts[0], int(parts[1]), int(parts[2])))
                    if {max_regions} and len(regions) >= {max_regions}:
                        break
            def fast():
                return len(pysamx.fetch_regions_file(bam_path, regions, threads=1))
            def slow():
                seen = set()
                with pysamx.AlignmentFile(bam_path, "rb", threads=1) as f:
                    for c, s, e in regions:
                        for r in f.fetch(c, s, e):
                            seen.add((r.reference_id, r.reference_start, r.flag, r.query_name))
                return len(seen)
            for _ in range({warmup}):
                fast(); slow()
            tf, ts = [], []
            for i in range({runs}):
                order = ((fast, tf), (slow, ts)) if i % 2 == 0 else ((slow, ts), (fast, tf))
                for fn, times in order:
                    t0 = time.perf_counter(); n = fn(); times.append(time.perf_counter() - t0)
                    if fn is fast: nf = n
                    else: ns = n
            print(json.dumps({{"fast": tf, "baseline": ts, "n_fast": nf, "n_baseline": ns, "region_count": len(regions)}}))
            """
        )
        results["multi_region_bed"] = _run_track_b_subprocess(code, cpuset, use_taskset)
        if oracle_python is not None or docker_img is not None:
            try:
                oracle_ds = {**ds, "max_regions": max_regions}
                oracle = _run_worker(
                    "pysam",
                    "multi_region_bed",
                    oracle_ds,
                    1,
                    warmup,
                    runs,
                    cpuset,
                    use_taskset,
                    docker_img,
                    oracle_python=oracle_python,
                    timeout_s=900,
                )
                results["multi_region_bed"]["pysam"] = oracle
                if oracle["checksum"] != results["multi_region_bed"].get("n_fast"):
                    results["multi_region_bed"]["status"] = "checksum_mismatch"
            except Exception as exc:
                results["multi_region_bed"] = {
                    "status": "error",
                    "reason": str(exc).splitlines()[0][:200],
                }
    elif not ds.get("bed"):
        results["multi_region_bed"] = {
            "status": "skipped",
            "reason": "BED dataset not available",
        }
    else:
        results["multi_region_bed"] = {
            "status": "skipped",
            "reason": "fetch_regions_file not present",
        }

    # 5. Free-threaded 3.14t 1/2/4/8-thread scaling on disjoint HG002 regions
    if wanted("ft314_scaling"):
        results["ft314_scaling"] = _run_ft314_scaling(
            ds, cpuset, use_taskset, quick, ft314_python, max(1, warmup), max(3, runs)
        )
    return {name: result for name, result in results.items() if wanted(name)}


def _run_track_b_subprocess(
    code: str, cpuset: str | None, use_taskset: bool
) -> dict[str, Any]:
    cmd: list[str] = []
    if use_taskset and cpuset:
        cmd.extend(["taskset", "-c", cpuset])
    cmd.extend([sys.executable, "-c", code])
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, check=False, timeout=300
        )
        if proc.returncode != 0:
            return {
                "status": "error",
                "reason": proc.stderr.strip().splitlines()[-1]
                if proc.stderr.strip()
                else f"exit {proc.returncode}",
            }
        data = json.loads(proc.stdout.strip().splitlines()[-1])
        fast_s = _stats(data["fast"])
        base_s = _stats(data["baseline"])
        speedup = (
            round(base_s["median"] / fast_s["median"], 2)
            if fast_s["median"] and base_s["median"]
            else None
        )
        return {
            "status": "ok"
            if data.get("n_fast") == data.get("n_baseline")
            else "checksum_mismatch",
            "region_count": data.get("region_count"),
            "fast": fast_s,
            "baseline": base_s,
            "speedup": speedup,
            "n_fast": data.get("n_fast"),
            "n_baseline": data.get("n_baseline"),
        }
    except Exception as exc:
        return {"status": "error", "reason": str(exc)}


def _run_ft314_scaling(
    ds: dict[str, Any],
    cpuset: str | None,
    use_taskset: bool,
    quick: bool,
    ft314_python: Path | None = None,
    warmup: int = 1,
    runs: int = 3,
) -> dict[str, Any]:
    py314 = ft314_python if ft314_python is not None else DEFAULT_FT314_PYTHON
    if not py314.is_file():
        return {"status": "skipped", "reason": f"{py314} not found"}

    # Check that pysamx is importable under 3.14t.
    probe = subprocess.run(
        [
            str(py314),
            "-c",
            "import sys, pysamx; print(getattr(sys, '_is_gil_enabled', lambda: True)())",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if probe.returncode != 0:
        return {
            "status": "skipped",
            "reason": "pysamx not installed in ft314 venv",
        }
    gil_enabled = probe.stdout.strip().splitlines()[-1] == "True"

    bam_path = str(Path(ds["data_dir"]) / ds["indexed_bam"])
    contig = ds["contig"]
    start0 = int(ds["start0"])
    win_len = 5_000 if quick else 20_000
    n_regions = 8
    regions = [
        (contig, start0 + i * win_len * 2, start0 + i * win_len * 2 + win_len)
        for i in range(n_regions)
    ]

    code = textwrap.dedent(
        f"""
        import concurrent.futures, json, time, pysamx
        path = {bam_path!r}
        regions = {regions!r}
        def scan_region(reg):
            c, s, e = reg
            n = 0
            with pysamx.AlignmentFile(path, "rb", threads=1) as f:
                for _ in f.fetch(c, s, e):
                    n += 1
            return n
        def run(nthreads):
            if nthreads == 1:
                return sum(scan_region(r) for r in regions)
            with concurrent.futures.ThreadPoolExecutor(max_workers=nthreads) as ex:
                return sum(ex.map(scan_region, regions))
        out = {{str(n): {{"samples_s": [], "reads": 0}} for n in (1, 2, 4, 8)}}
        for n in (1, 2, 4, 8):
            for _ in range({warmup}): run(n)
        for i in range({runs}):
            for n in ((1, 2, 4, 8) if i % 2 == 0 else (8, 4, 2, 1)):
                t0 = time.perf_counter(); total = run(n)
                out[str(n)]["samples_s"].append(time.perf_counter() - t0)
                out[str(n)]["reads"] = total
        print(json.dumps(out))
        """
    )
    cmd: list[str] = []
    if use_taskset and cpuset:
        cmd.extend(["taskset", "-c", cpuset])
    cmd.extend([str(py314), "-c", code])
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, check=False, timeout=300
        )
        if proc.returncode != 0:
            return {"status": "error", "reason": proc.stderr.strip()[-400:]}
        timings = json.loads(proc.stdout.strip().splitlines()[-1])
        for v in timings.values():
            v["timing"] = _stats(v.pop("samples_s"))
            v["elapsed_s"] = v["timing"]["median"]
        if len({v["reads"] for v in timings.values()}) != 1:
            raise RuntimeError("Free-threaded scaling checksum mismatch")
        t1 = timings["1"]["elapsed_s"]
        for k, v in timings.items():
            v["scaling"] = round(t1 / v["elapsed_s"], 2) if v["elapsed_s"] > 0 else None
        return {
            "status": "ok",
            "gil_enabled": gil_enabled,
            "threads": timings,
        }
    except Exception as exc:
        return {"status": "error", "reason": str(exc)}


def _format_ms(val_s: float | None) -> str:
    if val_s is None:
        return "—"
    if val_s < 1.0:
        return f"{val_s * 1000:.1f} ms"
    return f"{val_s:.3f} s"


def _write_scoreboard(
    perf: dict[str, Any], mem: dict[str, Any], out_dir: Path, suffix: str = ""
) -> None:
    lines: list[str] = [
        "# pysamx vs pysam 0.24.1 Scoreboard",
        "",
        f"- **Git:** `{perf['git_sha']}` (dirty={perf['git_dirty']})",
        f"- **pysam HAVE_LIBDEFLATE:** `{perf['pysam_libdeflate']}`",
        f"- **Generated (UTC):** {perf['timestamp_utc']}",
        f"- **Dataset tier:** `{perf['dataset']['tier']}` (`{perf['dataset']['data_dir']}`)",
        f"- **Mode:** {'`--quick`' if perf['quick'] else 'full'} (warmup={perf['warmup']}, runs={perf['runs']})",
        f"- **CPU pinning:** `{perf['cpuset'] or 'none'}` (taskset={perf['taskset_used']})",
        f"- **Oracle image:** `{perf['oracle_image'] or 'skipped'}`",
        "",
        "- **RSS:** per-process peak (Linux `/proc/self/status` VmHWM; macOS rusage; Windows working set).",
        "  CLI rows sum worker and external-child peaks; these need not occur simultaneously.",
        "  Linux child VmHWM is sampled every 1 ms while the external command runs.",
        "## Track A — 1:1 pysam parity",
        "",
        "| Benchmark | Threads | pysam median (IQR) | pysamx median (IQR) | Speedup | pysam RSS (MiB) | pysamx RSS (MiB) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name in TRACK_A_NAMES:
        entry = perf["track_a"].get(name)
        if not entry:
            continue
        if entry.get("status") == "skipped":
            lines.append(
                f"| `{name}` | — | skipped | {entry.get('reason', '')} | — | — | — |"
            )
            continue
        for tmode, res in sorted(
            entry.get("modes", {}).items(), key=lambda item: item[0] != "1"
        ):
            ps = res.get("pysam", {}).get("timing", {})
            px = res.get("pysamx", {}).get("timing", {})
            ps_str = (
                f"{_format_ms(ps['median'])} ({_format_ms(ps['iqr'])})"
                if ps.get("median") is not None
                else "—"
            )
            px_str = (
                f"{_format_ms(px['median'])} ({_format_ms(px['iqr'])})"
                if px.get("median") is not None
                else "—"
            )
            sp = f"**{res['speedup']:.2f}×**" if res.get("speedup") is not None else "—"
            if res.get("status") in ("checksum_mismatch", "error"):
                sp = res["status"]
            mem_entry = mem["track_a"].get(name, {}).get(tmode, {})
            ps_rss = (
                f"{mem_entry['pysam_mib']:.1f}"
                if mem_entry.get("pysam_mib") is not None
                else "—"
            )
            px_rss = (
                f"{mem_entry['pysamx_mib']:.1f}"
                if mem_entry.get("pysamx_mib") is not None
                else "—"
            )
            lines.append(
                f"| `{name}` | {'threads=1' if tmode == '1' else 'default (pysamx 4t vs pysam 1t)'} | {ps_str} | {px_str} | {sp} | {ps_rss} | {px_rss} |"
            )

    lines.extend(["", "## Track B — Fast Paths & Free-threaded 3.14t Scaling", ""])
    lines.append(
        "| Benchmark | Status | Baseline median | Fast-path median | Speedup / Detail |"
    )
    lines.append("|---|---|---:|---:|---|")
    for name, res in perf["track_b"].items():
        st = res.get("status", "skipped")
        if st == "ok" and name == "ft314_scaling":
            tinfo = ", ".join(
                f"{k}t={v['elapsed_s']:.3f}s ({v['scaling']}×)"
                for k, v in res["threads"].items()
            )
            lines.append(
                f"| `{name}` | ok (gil={res['gil_enabled']}) | — | — | {tinfo} |"
            )
        elif st == "ok":
            bmed = _format_ms(res["baseline"]["median"])
            fmed = _format_ms(res["fast"]["median"])
            sp = f"**{res['speedup']:.2f}×**" if res.get("speedup") is not None else "—"
            label = (
                f"{name} ({res['region_count']} regions, threads=1)"
                if res.get("region_count") is not None
                else name
            )
            lines.append(f"| `{label}` | ok | {bmed} | {fmed} | {sp} |")
        else:
            lines.append(f"| `{name}` | {st} | — | — | {res.get('reason', '')} |")

    res_dir = out_dir / "results"
    if res_dir.is_dir():
        plat_files = sorted(res_dir.glob("*.json"))
        if plat_files:
            lines.extend(["", "## Cross-Platform Verification", ""])
            lines.append(
                "| Platform | Arch / Python | Rust tests | Pytest | 3.14t | Parity Hash | Native Bench |"
            )
            lines.append("|---|---|---:|---:|---|---|---|")
            for pf in plat_files:
                try:
                    d = json.loads(pf.read_text(encoding="utf-8"))
                except Exception:
                    continue
                plat = d.get("platform", pf.stem)
                arch_py = f"{d.get('arch', '?')} / Py {d.get('python', '?')}"
                rust_s = "pass" if d.get("cargo_test_ok") else "fail"
                py_s = (
                    f"{d.get('pytest_passed', '?')} passed"
                    if d.get("pytest_ok")
                    else "fail"
                )
                ft_s = d.get("ft314_summary", "—")
                h_s = (
                    "match"
                    if d.get("parity_ok")
                    else ("—" if d.get("parity_ok") is None else "MISMATCH")
                )
                b_s = d.get("bench_summary", "—")
                lines.append(
                    f"| `{plat}` | {arch_py} | {rust_s} | {py_s} | {ft_s} | {h_s} | {b_s} |"
                )

    (out_dir / f"scoreboard{suffix}.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--quick", action="store_true", help="Fast smoke run (200k records, 2 runs)."
    )
    parser.add_argument(
        "--runs", type=int, default=5, help="Timed runs per benchmark (default: 5)."
    )
    parser.add_argument(
        "--warmup", type=int, default=1, help="Warmup runs per benchmark (default: 1)."
    )
    parser.add_argument(
        "--cpuset",
        type=str,
        default=DEFAULT_CPUSET,
        help="CPU pinning list (default: 40-47).",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help="Override benchmark dataset directory.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "metrics",
        help="Output directory (default: metrics/).",
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help="Comma-separated substring filter for benchmarks.",
    )
    parser.add_argument(
        "--skip-oracle", action="store_true", help="Skip Docker pysam 0.24.1 oracle."
    )
    parser.add_argument(
        "--oracle-python",
        type=Path,
        default=None,
        help="Native Python executable with pysam 0.24.1 installed (alternative to Docker oracle, e.g. macOS).",
    )
    parser.add_argument(
        "--ft314-python",
        type=Path,
        default=None,
        help="Free-threaded Python 3.14t executable for Track B scaling.",
    )
    parser.add_argument(
        "--suffix",
        type=str,
        default="",
        help="Optional output filename suffix (e.g. '-windows' -> perf-windows.json, scoreboard-windows.md).",
    )
    parser.add_argument(
        "--threads-modes",
        type=str,
        default="1,default",
        help="Comma-separated thread modes for Track A: '1', 'default' (default: '1,default').",
    )


def run_benchmarks(args: argparse.Namespace) -> int:
    runs = 2 if args.quick and args.runs == 5 else args.runs
    warmup = args.warmup
    if runs < 1 or warmup < 0:
        raise ValueError("runs must be positive and warmup non-negative")
    use_taskset = _cpuset_available(args.cpuset)
    oracle_py: Path | None = args.oracle_python
    if oracle_py is not None:
        oracle_ok = oracle_py.is_file()
        oracle_label = f"native:{oracle_py}"
        docker_img = None
    else:
        oracle_ok = (not args.skip_oracle) and _docker_available()
        docker_img = reference_image() if oracle_ok else None
        oracle_label = docker_img or "skipped"
    ds = _detect_dataset(args.data_dir, args.quick)
    ds["quick"] = args.quick
    data_path = Path(ds["data_dir"])
    vcfs = sorted(data_path.rglob("*.vcf.gz")) + sorted(data_path.rglob("*.bcf"))
    ds["vcf"] = str(vcfs[0].relative_to(data_path)) if vcfs else None
    ds["vcf_synth"] = False
    indexed = [
        p
        for p in sorted(data_path.rglob("*.bed.gz"))
        + sorted(data_path.rglob("*.vcf.gz"))
        if Path(str(p) + ".tbi").is_file()
    ]
    ds["tabix"] = str(indexed[0].relative_to(data_path)) if indexed else None
    ds["tabix_synth"] = False

    synth_tmp: tempfile.TemporaryDirectory[str] | None = None
    # Always create the paired synthetic VCF/BCF so BCF is measured on every
    # platform and dataset tier, including --quick.
    import pysamx

    synth_tmp = tempfile.TemporaryDirectory(prefix="pysamx_bench_synth_")
    synth_root = Path(synth_tmp.name)
    if sys.platform != "win32":
        os.chmod(synth_root, 0o755)
    ds["synth_dir"] = str(synth_root)
    if ds["tabix"] is None:
        n_bed = 5_000 if args.quick else 50_000
        bed_raw = synth_root / "bench_tabix.bed"
        with bed_raw.open("w", encoding="ascii", newline="\n") as fh:
            for i in range(n_bed):
                s = i * 5
                fh.write(f"chr1\t{s}\t{s + 50}\tfeat_{i}\t{(i % 1000)}\t+\n")
        pysamx.tabix_index(str(bed_raw), preset="bed", force=True)
        ds["tabix"] = "bench_tabix.bed.gz"
        ds["tabix_synth"] = True
    n_vcf = 20_000
    vcf_raw = synth_root / "synth.vcf"
    with vcf_raw.open("w", encoding="ascii", newline="\n") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=5000000>\n"
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
        )
        bases = ("A", "C", "G", "T")
        gts = ("0/0", "0/1", "1/1", "0|1")
        for i in range(n_vcf):
            pos = i * 10 + 1
            ref = bases[i & 3]
            alt = bases[(i + 1) & 3]
            dp = 20 + (i % 60)
            fh.write(
                f"chr1\t{pos}\trs{i}\t{ref}\t{alt}\t50\tPASS\tDP={dp};AF=0.25\tGT:DP\t"
                f"{gts[i & 3]}:{dp}\t{gts[(i + 1) & 3]}:{dp}\t{gts[(i + 2) & 3]}:{dp}\t{gts[(i + 3) & 3]}:{dp}\n"
            )
    pysamx.tabix_index(str(vcf_raw), preset="vcf", force=True)
    with pysamx.VariantFile(str(vcf_raw) + ".gz") as src:
        with pysamx.VariantFile(
            str(synth_root / "synth.bcf"), "wb", header=src.header
        ) as dst:
            for record in src:
                dst.write(record)
    ds["bcf"] = "synth.bcf"
    if ds["vcf"] is None:
        ds["vcf"] = "synth.vcf.gz"
        ds["vcf_synth"] = True
    try:
        git_sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=REPO_ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        git_dirty = bool(
            subprocess.check_output(
                ["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True
            )
        )
    except subprocess.CalledProcessError:
        git_sha = os.environ.get("PYSAMX_GIT_SHA", "unknown")
        git_dirty = os.environ.get("PYSAMX_GIT_DIRTY", "1") == "1"
    libdeflate = None
    if oracle_ok:
        probe_code = "import pysam, pysam.config; print(pysam.config.HAVE_LIBDEFLATE)"
        probe_cmd = (
            [str(oracle_py), "-c", probe_code]
            if oracle_py
            else ["docker", "run", "--rm", docker_img, "python", "-c", probe_code]
        )
        probe = subprocess.run(probe_cmd, capture_output=True, text=True, check=True)
        libdeflate = bool(int(probe.stdout.strip()))
    metadata = {
        "git_sha": git_sha,
        "git_dirty": git_dirty,
        "pysam_libdeflate": libdeflate,
    }
    only_filters = (
        [x.strip() for x in args.only.split(",") if x.strip()] if args.only else []
    )
    thread_modes = [x.strip() for x in args.threads_modes.split(",") if x.strip()]
    suffix: str = args.suffix or ""

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    print(
        f"pysamx bench: dataset={ds['tier']} ({ds['data_dir']}), "
        f"quick={args.quick}, warmup={warmup}, runs={runs}, "
        f"cpuset={args.cpuset if use_taskset else 'unpinned'}, "
        f"oracle={oracle_label}"
    )

    track_a: dict[str, Any] = {}
    mem_a: dict[str, Any] = {}

    for name in TRACK_A_NAMES:
        if only_filters and not any(flt in name for flt in only_filters):
            continue
        missing = _check_missing_dataset_file(name, ds)
        if missing:
            print(f"SKIP {name}: {missing}")
            track_a[name] = {"status": "skipped", "reason": missing}
            continue

        # import_time does not depend on threads.
        modes_for_bench = ["default"] if name == "import_time" else thread_modes
        mode_results: dict[str, Any] = {}
        mem_modes: dict[str, Any] = {}
        for tmode in modes_for_bench:
            t_arg = 1 if tmode == "1" else None
            print(f"RUN  {name} [threads={tmode}] ...", flush=True)
            entry: dict[str, Any] = {}
            mem_entry: dict[str, Any] = {}
            if oracle_ok:
                try:
                    entry["pysam"] = _run_worker(
                        "pysam",
                        name,
                        ds,
                        t_arg,
                        warmup,
                        runs,
                        args.cpuset,
                        use_taskset,
                        docker_img,
                        oracle_python=oracle_py,
                    )
                    mem_entry["pysam_mib"] = entry["pysam"]["maxrss_mib"]
                except Exception as exc:
                    print(f"  WARN pysam {name}: {exc}", file=sys.stderr)
                    entry["pysam"] = {"error": str(exc)}
            try:
                entry["pysamx"] = _run_worker(
                    "pysamx",
                    name,
                    ds,
                    t_arg,
                    warmup,
                    runs,
                    args.cpuset,
                    use_taskset,
                    None,
                )
                mem_entry["pysamx_mib"] = entry["pysamx"]["maxrss_mib"]
            except Exception as exc:
                print(f"  WARN pysamx {name}: {exc}", file=sys.stderr)
                entry["pysamx"] = {"error": str(exc)}

            ps_med = entry.get("pysam", {}).get("timing", {}).get("median")
            px_med = entry.get("pysamx", {}).get("timing", {}).get("median")
            if ps_med and px_med:
                entry["speedup"] = round(ps_med / px_med, 3)
            ps_rss = mem_entry.get("pysam_mib")
            px_rss = mem_entry.get("pysamx_mib")
            if ps_rss and px_rss:
                mem_entry["ratio_pysam_over_pysamx"] = round(ps_rss / px_rss, 3)

            if any("error" in entry.get(target, {}) for target in ("pysam", "pysamx")):
                entry["status"] = "error"
            elif (
                oracle_ok and entry["pysam"]["checksum"] != entry["pysamx"]["checksum"]
            ):
                entry["status"] = "checksum_mismatch"
                entry.pop("speedup", None)
            else:
                entry["status"] = "ok"
            sp_str = f" ({entry['speedup']:.2f}x)" if "speedup" in entry else ""
            print(
                f"  -> pysam={_format_ms(ps_med)} vs pysamx={_format_ms(px_med)}{sp_str} | "
                f"RSS pysam={ps_rss or '—'} MiB vs pysamx={px_rss or '—'} MiB"
            )
            if entry["status"] != "ok":
                print(
                    f"FAIL {name} [threads={tmode}]: {entry['status']}", file=sys.stderr
                )
            mode_results[tmode] = entry
            mem_modes[tmode] = mem_entry

        status = (
            "checksum_mismatch"
            if any(r["status"] == "checksum_mismatch" for r in mode_results.values())
            else (
                "error"
                if any(r["status"] == "error" for r in mode_results.values())
                else "ok"
            )
        )
        track_a[name] = {"status": status, "modes": mode_results}
        mem_a[name] = mem_modes

    print("\nRunning Track B (fast paths & free-threaded 3.14t) ...", flush=True)
    track_b = _run_track_b(
        ds,
        warmup,
        runs,
        args.cpuset,
        use_taskset,
        args.quick,
        ft314_python=args.ft314_python,
        only_filters=only_filters,
        oracle_python=oracle_py if oracle_ok else None,
        docker_img=docker_img,
    )
    for bname, bres in track_b.items():
        print(f"  Track B {bname}: {bres.get('status')} {bres.get('reason', '')}")

    now = dt.datetime.now(dt.timezone.utc).isoformat()
    perf = {
        **metadata,
        "timestamp_utc": now,
        "host": platform.node(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "quick": args.quick,
        "warmup": warmup,
        "runs": runs,
        "cpuset": args.cpuset if use_taskset else None,
        "taskset_used": use_taskset,
        "oracle_image": oracle_label if oracle_ok else None,
        "dataset": ds,
        "track_a": track_a,
        "track_b": track_b,
    }
    mem = {
        **metadata,
        "timestamp_utc": now,
        "dataset_tier": ds["tier"],
        "cpuset": args.cpuset if use_taskset else None,
        "track_a": mem_a,
    }

    (out_dir / f"perf{suffix}.json").write_text(
        json.dumps(perf, indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / f"mem{suffix}.json").write_text(
        json.dumps(mem, indent=2) + "\n", encoding="utf-8"
    )
    _write_scoreboard(perf, mem, out_dir, suffix=suffix)
    print(
        f"\nWrote {out_dir / f'perf{suffix}.json'}, {out_dir / f'mem{suffix}.json'}, {out_dir / f'scoreboard{suffix}.md'}"
    )
    if synth_tmp is not None:
        synth_tmp.cleanup()
    return int(
        any(
            r.get("status") in ("error", "checksum_mismatch")
            for r in [*track_a.values(), *track_b.values()]
        )
    )


def cmd_bench(args: argparse.Namespace) -> int:
    return run_benchmarks(args)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pysamx_harness.bench",
        description="Benchmark native pysamx vs Docker pysam 0.24.1 oracle.",
    )
    add_arguments(parser)
    return run_benchmarks(parser.parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
