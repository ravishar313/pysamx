# Reference oracle image: pinned Linux pysam 0.24.1 (htslib 1.24 / samtools 1.24)
# Used exclusively by `pysamx_harness` for differential parity and bidirectional cross-read tests.
FROM python:3.12-slim-bookworm

ARG PYSAM_VERSION=0.24.1

RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates procps time \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
      "pysam==${PYSAM_VERSION}" \
      "pytest>=8.3,<9" \
      "numpy>=2.0,<3" \
      "polars>=1.0,<2" \
      "pyarrow>=18.0"

# Never fetch remote CRAM references from EBI during offline conformance tests.
ENV REF_PATH=: REF_CACHE=/tmp/ref_cache
WORKDIR /work
CMD ["python", "-c", "import pysam; print('pysam', pysam.__version__, 'samtools', pysam.__samtools_version__)"]
