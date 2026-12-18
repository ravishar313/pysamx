"""End-to-end HTTP Range I/O tests via merged samx-core@07db9384."""

from __future__ import annotations

import functools
import http.server
import os
import re
import threading
from pathlib import Path

import numpy as np
import polars as pl
import pytest

import pysamx

MPILEUP_DIR = Path(__file__).resolve().parent / "data" / "small" / "mpileup"
RANGE_RE = re.compile(r"^bytes=(\d+)-(\d*)$")


class RangeRequestHandler(http.server.SimpleHTTPRequestHandler):
    """Minimal HTTP/1.1 Range-capable static file handler for tests."""

    protocol_version = "HTTP/1.1"

    def log_message(self, format: str, *args: object) -> None:  # noqa: A002
        return

    def _serve(self, send_body: bool) -> None:
        path = self.translate_path(self.path)
        if not os.path.isfile(path):
            body = b"not found"
            self.send_response(404)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            if send_body:
                self.wfile.write(body)
            return

        size = os.path.getsize(path)
        range_hdr = self.headers.get("Range")
        if range_hdr:
            m = RANGE_RE.match(range_hdr.strip())
            if not m:
                self.send_response(416)
                self.send_header("Content-Range", f"bytes */{size}")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            start = int(m.group(1))
            end = int(m.group(2)) if m.group(2) else size - 1
            if start >= size:
                self.send_response(416)
                self.send_header("Content-Range", f"bytes */{size}")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            end = min(end, size - 1)
            length = end - start + 1
            self.send_response(206)
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
            self.send_header("Content-Length", str(length))
            self.end_headers()
            if send_body:
                with open(path, "rb") as fh:
                    fh.seek(start)
                    self.wfile.write(fh.read(length))
            return

        self.send_response(200)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(size))
        self.end_headers()
        if send_body:
            with open(path, "rb") as fh:
                self.wfile.write(fh.read())

    def do_HEAD(self) -> None:  # noqa: N802
        self._serve(send_body=False)

    def do_GET(self) -> None:  # noqa: N802
        self._serve(send_body=True)


@pytest.fixture(scope="module")
def http_root() -> str:
    handler = functools.partial(RangeRequestHandler, directory=str(MPILEUP_DIR))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{port}"
    finally:
        server.shutdown()
        server.server_close()


def test_remote_http_alignment_sequential_and_indexed(http_root: str) -> None:
    local_path = MPILEUP_DIR / "small.bam"
    url = f"{http_root}/small.bam"

    with pysamx.AlignmentFile(local_path, "rb") as local, pysamx.AlignmentFile(url, "rb") as remote:
        assert remote.is_bam
        assert remote.references == local.references
        assert remote.lengths == local.lengths
        assert remote.has_index()

        local_all = [(r.query_name, r.flag, r.reference_start, r.cigarstring) for r in local]
        remote_all = [(r.query_name, r.flag, r.reference_start, r.cigarstring) for r in remote]
        assert remote_all == local_all
        assert len(remote_all) == 176

        local_win = [
            (r.query_name, r.reference_start, r.mapping_quality)
            for r in local.fetch("17", 10, 80)
        ]
        remote_win = [
            (r.query_name, r.reference_start, r.mapping_quality)
            for r in remote.fetch("17", 10, 80)
        ]
        assert remote_win == local_win
        assert len(remote_win) > 0

        # Fast paths also work transparently over HTTP!
        df_local = pl.DataFrame(local.fetch_arrow("17", 10, 80))
        df_remote = pl.DataFrame(remote.fetch_arrow("17", 10, 80))
        assert df_remote.to_dict(as_series=False) == df_local.to_dict(as_series=False)

        cov_local = local.count_coverage("17", 10, 80, as_numpy=True)
        cov_remote = remote.count_coverage("17", 10, 80, as_numpy=True)
        assert np.array_equal(cov_remote, cov_local)

        plp_local = local.pileup_numpy("17", 10, 80)
        plp_remote = remote.pileup_numpy("17", 10, 80)
        assert np.array_equal(plp_remote, plp_local)

        filt_local = [r.query_name for r in local.fetch("17", 10, 80, min_mapq=30)]
        filt_remote = [r.query_name for r in remote.fetch("17", 10, 80, min_mapq=30)]
        assert filt_remote == filt_local


def test_remote_http_fasta_faidx(http_root: str) -> None:
    local_fa = MPILEUP_DIR / "mpileup.ref.fa"
    url = f"{http_root}/mpileup.ref.fa"

    with pysamx.FastaFile(local_fa) as local, pysamx.FastaFile(url) as remote:
        assert remote.references == local.references
        assert remote.lengths == local.lengths
        assert remote.fetch("17", 0, 120) == local.fetch("17", 0, 120)
        assert remote.fetch(region="17:25-75") == local.fetch(region="17:25-75")
