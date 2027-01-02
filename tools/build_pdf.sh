#!/usr/bin/env bash
#==============================================================================
# build_pdf.sh — build the PyFEM manual as a PDF
#
# Usage:
#
#   tools/build_pdf.sh <label> [<output.pdf>]
#
#   <label>       the version printed on the title page: latest, develop, or
#                 a release such as 2026.12
#   <output.pdf>  where to put the PDF (default: PyFEM-<label>.pdf in the
#                 current folder)
#
# The manual is built with Sphinx and XeLaTeX (latexmk). It needs a TeX
# installation with xelatex; the workflow .github/workflows/publish-docs.yml
# installs one and uploads the PDF to a GitHub release:
#
#   latest     release "manual-latest", file PyFEM-latest.pdf
#   develop    release "manual-develop", file PyFEM-develop.pdf
#   <version>  release <version>,        file PyFEM-<version>.pdf
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }

LABEL="${1:-}"
case "${LABEL}" in
  -h|--help|"") sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"
                [[ -n "${LABEL}" ]] && exit 0 || exit 1 ;;
esac
[[ "${LABEL}" == latest || "${LABEL}" == develop || "${LABEL}" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]] \
  || die "label '${LABEL}' is not 'latest', 'develop' or a version YYYY.MM[.patch]"
OUTPUT="${2:-PyFEM-${LABEL}.pdf}"

command -v xelatex >/dev/null || die "xelatex not found; install a TeX distribution with XeLaTeX"
command -v latexmk >/dev/null || die "latexmk not found"

BUILD="$(mktemp -d)"
trap 'rm -rf "${BUILD}"' EXIT

info "Building the PyFEM manual (PDF, '${LABEL}')"
# The API pages in doc/_api are generated, not committed.
make -C "${ROOT_DIR}/doc" apidoc
sphinx-build -M latexpdf "${ROOT_DIR}/doc" "${BUILD}" -q -E \
             -D version="${LABEL}" -D release="${LABEL}"

[[ -f "${BUILD}/latex/PyFEM.pdf" ]] || die "no PDF produced; see the LaTeX log above"
mkdir -p "$(dirname "${OUTPUT}")"
cp "${BUILD}/latex/PyFEM.pdf" "${OUTPUT}"
info "Wrote ${OUTPUT} ($(du -h "${OUTPUT}" | cut -f1))"
