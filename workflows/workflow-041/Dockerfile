# Display campaign repertoire analysis: fastp + abstar.
#
# A plain slim base, not conda, and not a CUDA base. Every node in this workflow runs on CPU:
# the annotator is Rust and the rest is counting, so a 40 M-read campaign needs no GPU at all.
# That is the economic point of the workflow — see README "Requirements".
#
# Nothing in this image reaches the network at run time. abstar's wheels bundle the germline
# databases (upstream README: "they include the germline databases, so there is nothing else to
# install and no network access at run time"), and fastp needs no reference data. There is no
# egress node, which is stronger than workflow-040 managed.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# fastp 1.4.0 as the upstream static binary rather than the Debian package, so the version is
# pinned to what the nodes were tested against instead of whatever the base image's snapshot
# carries. MIT licensed.
ARG FASTP_VERSION=1.4.0
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl \
    && curl -sSL -o /usr/local/bin/fastp "http://opengene.org/fastp/fastp.${FASTP_VERSION}" \
    && chmod +x /usr/local/bin/fastp \
    && apt-get purge -y curl \
    && apt-get autoremove -y \
    && rm -rf /var/lib/apt/lists/*

# abstar 1.1.0 (MIT, brineylab/abstar). The Rust annotator plus its bundled germline databases;
# polars comes with it. Pinned exactly: the AIRR column set this workflow reads is the one
# 1.1.0 emits, and node 04 asserts the columns it needs are present rather than trusting it.
#
# scipy supplies the Fisher exact test in node 06 — a hypergeometric tail, and not worth
# hand-rolling where a wrong implementation would be invisible in the output. Node 08 builds its
# HTML from plain string assembly and inline SVG, so there is no template engine and no plotting
# library here.
RUN pip install --no-cache-dir \
      abstar==1.1.0 \
      "scipy>=1.14"

# Prove at build time that the germline databases really are bundled and that the IG V/D/J
# alleles really are OGRDB-sourced, rather than discovering either in node 04. The licensing
# position of this image depends on the second one: IMGT-derived alleles exist in the database
# (IG constant regions and the TR loci) and this workflow never calls them. See the pipeline
# doc, "Germline licensing was the real blocker".
RUN python -c "\
import csv, pathlib, abstar; \
root = pathlib.Path(abstar.__file__).parent / 'germline_dbs' / 'human'; \
rows = list(csv.DictReader(open(root / 'alleles.tsv'), delimiter='\t')); \
ig = [r for r in rows if r['locus'].startswith('IG') and r['segment'] in ('V', 'D', 'J')]; \
bad = sorted({r['source'] for r in ig if 'imgt' in r['source'].lower()}); \
assert ig, 'no IG V/D/J alleles found in the bundled human database'; \
assert not bad, f'IMGT-sourced IG V/D/J alleles present: {bad}'; \
print(f'germline ok: {len(ig)} IG V/D/J alleles, all OGRDB-sourced')" \
    || (echo "germline provenance check failed" && exit 1)

# Smoke-test the annotator on a generated sequence at build time, so a broken wheel surfaces
# here and not three nodes into a user's campaign.
RUN python -c "\
import abstar; \
gen = abstar.generate(3, 'IGH', seed=1, preset='naive'); \
df = abstar.run([(f'r{i}', s) for i, s in enumerate(gen['sequence'].to_list())], locus='IGH'); \
assert df.height == 3, f'expected 3 annotations, got {df.height}'; \
assert 'cdr3_aa' in df.columns and 'v_call' in df.columns; \
print('abstar ok:', df.height, 'sequences annotated')"

RUN fastp --version

WORKDIR /workspace
