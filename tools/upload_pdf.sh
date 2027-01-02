#!/usr/bin/env bash
#==============================================================================
# upload_pdf.sh — upload a PDF manual to a GitHub release of PyFEM
#
# Usage:
#
#   tools/upload_pdf.sh <label> <file.pdf>
#
#   latest     uploads to the release "manual-latest": a pre-release that only
#              holds the PDF of the newest manual. It is created on the first
#              upload; later uploads replace the PDF.
#   develop    the same for the branch develop: the release "manual-develop".
#   <version>  uploads to the release <version> (for example 2026.12). The
#              tag must exist; the release is created, with generated release
#              notes, when it does not exist yet.
#
# An existing file of the same name is replaced. Prints the download address
# as "url=<address>" (the format of $GITHUB_OUTPUT); messages go to stderr.
#
# Needs the GitHub CLI (gh) with a token allowed to write releases: in the
# workflow, GH_TOKEN=${{ github.token }} with "contents: write".
#
# Environment:
#   REPO     owner/name of the repository (default: $GITHUB_REPOSITORY, or
#            jjcremmers/PyFEM)
#   TARGET   commit for a newly created manual-latest or manual-develop tag
#            (default: $GITHUB_SHA, or the branch)
#==============================================================================

set -euo pipefail

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*" >&2; }

LABEL="${1:-}"
FILE="${2:-}"
[[ -n "${LABEL}" && -n "${FILE}" ]] || die "usage: $0 <label> <file.pdf>"
[[ -f "${FILE}" ]] || die "no such file: ${FILE}"
REPO="${REPO:-${GITHUB_REPOSITORY:-jjcremmers/PyFEM}}"
command -v gh >/dev/null || die "the GitHub CLI (gh) is not installed"

if [[ "${LABEL}" == latest || "${LABEL}" == develop ]]; then
  RELEASE="manual-${LABEL}"
  if [[ "${LABEL}" == latest ]]; then BRANCH=main; else BRANCH=develop; fi
  TARGET="${TARGET:-${GITHUB_SHA:-${BRANCH}}}"
  if ! gh release view "${RELEASE}" --repo "${REPO}" >/dev/null 2>&1; then
    info "Creating the pre-release ${RELEASE}"
    gh release create "${RELEASE}" --repo "${REPO}" --target "${TARGET}" \
       --prerelease --title "PyFEM manual (${LABEL}, PDF)" \
       --notes "The PDF of the PyFEM manual of the newest code on ${BRANCH}. It is replaced on every push to ${BRANCH} by the workflow publish-docs.

This is not a release of PyFEM: releases are named after their version, such as 2026.12. All versions and their manuals are listed at https://jorisremmers.com/pyfem/versions/." >&2
  fi
elif [[ "${LABEL}" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]]; then
  RELEASE="${LABEL}"
  if ! gh release view "${RELEASE}" --repo "${REPO}" >/dev/null 2>&1; then
    info "Creating the release ${RELEASE}"
    gh release create "${RELEASE}" --repo "${REPO}" --verify-tag \
       --title "PyFEM ${RELEASE}" --generate-notes >&2
  fi
else
  die "label '${LABEL}' is not 'latest', 'develop' or a version YYYY.MM[.patch]"
fi

info "Uploading $(basename "${FILE}") to release ${RELEASE}"
gh release upload "${RELEASE}" "${FILE}" --repo "${REPO}" --clobber >&2
echo "url=https://github.com/${REPO}/releases/download/${RELEASE}/$(basename "${FILE}")"
