"""End-to-end remote I/O tests (HTTP, S3, GCS, htsget, pileup, faidx) via samx-core@1213d34e."""

from __future__ import annotations

import base64
import functools
import http.server
import json
import os
import re
import threading
import urllib.parse
from pathlib import Path

import numpy as np
import polars as pl
import pytest

import pysamx

MPILEUP_DIR = Path(__file__).resolve().parent / "data" / "small" / "mpileup"
RANGE_RE = re.compile(r"^bytes=(\d+)-(\d*)$")


class CloudRangeRequestHandler(http.server.SimpleHTTPRequestHandler):
    """Minimal HTTP/1.1 Range-capable handler serving plain HTTP, S3 path-style,
    GCS JSON media, and GA4GH htsget ticket endpoints for local testing."""

    protocol_version = "HTTP/1.1"

    def log_message(self, format: str, *args: object) -> None:  # noqa: A002
        return

    def _resolve_local_file(self) -> Path | None:
        parsed = urllib.parse.urlsplit(self.path)
        rel = urllib.parse.unquote(parsed.path)
        # GCS: /storage/v1/b/<bucket>/o/<object>?alt=media
        if rel.startswith("/storage/v1/b/"):
            parts = rel.split("/o/", 1)
            if len(parts) == 2:
                rel = "/" + urllib.parse.unquote(parts[1])
        # S3 path-style: /<bucket>/<key>
        elif rel.startswith("/test-bucket/"):
            rel = rel[len("/test-bucket") :]
        candidate = (MPILEUP_DIR / rel.lstrip("/")).resolve()
        if candidate.is_file() and MPILEUP_DIR.resolve() in candidate.parents:
            return candidate
        return None

    def _serve_htsget_ticket(self, send_body: bool) -> None:
        raw = (MPILEUP_DIR / "small.bam").read_bytes()
        split = len(raw) // 2
        host = self.headers.get("Host", f"127.0.0.1:{self.server.server_address[1]}")
        ticket = {
            "htsget": {
                "format": "BAM",
                "urls": [
                    {
                        "url": "data:application/octet-stream;base64,"
                        + base64.b64encode(raw[:split]).decode("ascii")
                    },
                    {
                        "url": f"http://{host}/small.bam",
                        "headers": {"Range": f"bytes={split}-{len(raw) - 1}"},
                    },
                ],
            }
        }
        payload = json.dumps(ticket).encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "application/vnd.ga4gh.htsget.v1.2.0+json")
        self.send_header("Content-Length", str(len(payload)))
        self.end_headers()
        if send_body:
            self.wfile.write(payload)

    def _serve(self, send_body: bool) -> None:
        parsed = urllib.parse.urlsplit(self.path)
        if parsed.path == "/htsget/reads/small":
            self._serve_htsget_ticket(send_body)
            return

        file_path = self._resolve_local_file()
        if file_path is None:
            body = b"not found"
            self.send_response(404)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            if send_body:
                self.wfile.write(body)
            return

        size = os.path.getsize(file_path)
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
                with open(file_path, "rb") as fh:
                    fh.seek(start)
                    self.wfile.write(fh.read(length))
            return

        self.send_response(200)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(size))
        self.end_headers()
        if send_body:
            with open(file_path, "rb") as fh:
                self.wfile.write(fh.read())

    def do_HEAD(self) -> None:  # noqa: N802
        self._serve(send_body=False)

    def do_GET(self) -> None:  # noqa: N802
        self._serve(send_body=True)


@pytest.fixture(scope="module")
def http_root() -> str:
    handler = functools.partial(CloudRangeRequestHandler, directory=str(MPILEUP_DIR))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{port}"
    finally:
        server.shutdown()
        server.server_close()


def test_remote_http_alignment_pileup_and_fastpaths(http_root: str) -> None:
    local_path = MPILEUP_DIR / "small.bam"
    local_fa = MPILEUP_DIR / "mpileup.ref.fa"
    url = f"{http_root}/small.bam"
    fa_url = f"{http_root}/mpileup.ref.fa"

    with pysamx.AlignmentFile(local_path, "rb") as local, pysamx.AlignmentFile(url, "rb") as remote:
        assert remote.is_bam
        assert remote.is_remote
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

        # Remote pileup (with remote FASTA + BAQ!) via PR #31 ByteStream pileup::input
        local_plp = [
            (c.reference_pos, c.nsegments, c.get_query_sequences(mark_matches=True))
            for c in local.pileup("17", 20, 40, truncate=True, stepper="samtools", fastafile=local_fa)
        ]
        remote_plp = [
            (c.reference_pos, c.nsegments, c.get_query_sequences(mark_matches=True))
            for c in remote.pileup("17", 20, 40, truncate=True, stepper="samtools", fastafile=fa_url)
        ]
        assert remote_plp == local_plp
        assert len(remote_plp) > 0

        # Fast paths over HTTP (now using remote RawBamQuery directly!)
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


def test_remote_s3_gcs_and_htsget_cloud_io(
    http_root: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    local_path = MPILEUP_DIR / "small.bam"
    local_fa = MPILEUP_DIR / "mpileup.ref.fa"
    with pysamx.AlignmentFile(local_path, "rb") as local:
        expected_all = [r.query_name for r in local]
        expected_win = [r.query_name for r in local.fetch("17", 10, 80)]
        expected_plp = [
            (c.reference_pos, c.nsegments)
            for c in local.pileup("17", 20, 35, truncate=True)
        ]

    # 1. Amazon S3 (s3://) via custom endpoint + unsigned public mode
    monkeypatch.setenv("AWS_ENDPOINT_URL_S3", http_root)
    monkeypatch.setenv("AWS_NO_SIGN_REQUEST", "1")
    monkeypatch.setenv("AWS_EC2_METADATA_DISABLED", "1")
    assert pysamx.config.ENABLE_S3 == 1
    with pysamx.AlignmentFile("s3://test-bucket/small.bam", "rb") as s3_bam:
        assert s3_bam.is_remote
        assert s3_bam.has_index()
        assert [r.query_name for r in s3_bam.fetch("17", 10, 80)] == expected_win
        assert [
            (c.reference_pos, c.nsegments)
            for c in s3_bam.pileup("17", 20, 35, truncate=True)
        ] == expected_plp
    with pysamx.FastaFile("s3://test-bucket/mpileup.ref.fa") as s3_fa, pysamx.FastaFile(
        local_fa
    ) as loc_fa:
        assert s3_fa.fetch("17", 0, 80) == loc_fa.fetch("17", 0, 80)

    # 2. Google Cloud Storage (gs://) via custom endpoint
    monkeypatch.setenv("GCS_ENDPOINT_URL", http_root)
    monkeypatch.setenv("GCE_METADATA_DISABLED", "1")
    assert pysamx.config.ENABLE_GCS == 1
    with pysamx.AlignmentFile("gs://test-bucket/small.bam", "rb") as gs_bam:
        assert gs_bam.is_remote
        assert gs_bam.has_index()
        assert [r.query_name for r in gs_bam.fetch("17", 10, 80)] == expected_win

    # 3. GA4GH htsget (htsget://) mixing data: URI and HTTP Range blocks
    monkeypatch.setenv("HTSGET_INSECURE", "1")
    host_port = http_root.removeprefix("http://")
    with pysamx.AlignmentFile(f"htsget://{host_port}/htsget/reads/small", "rb") as hg_bam:
        assert hg_bam.is_remote
        assert not hg_bam.has_index()
        assert [r.query_name for r in hg_bam] == expected_all
