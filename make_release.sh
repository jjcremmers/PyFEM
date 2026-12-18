#!/usr/bin/env bash
#==============================================================================
# make_release.sh — make a PyFEM release
#
# Usage:
#
#   ./make_release.sh [<version>]
#
# <version> has the form YYYY.MM (for example 2026.12) and defaults to the
# current year and month. A second release in the same month gets a patch
# number: 2026.12.1.
#
# The script:
#
#   1. checks that the working tree is clean, that main is checked out and
#      up to date with origin, and that the tag does not exist yet;
#   2. sets the version in pyfem/__init__.py and CITATION.cff and commits
#      this as "Release <version>";
#   3. creates the annotated tag <version>;
#   4. pushes main and the tag to origin;
#   5. publishes the manual with tools/publish_docs.sh: the permanent copy in
#      pyfem/<version>/ on jjcremmers.github.io, pyfem/latest/, and the
#      landing page pyfem/index.html that lists all releases.
#
# Environment overrides:
#   RELEASE_REMOTE   remote to push the commit and tag to (default: origin)
#   RELEASE_BRANCH   branch to release from               (default: main)
#   NO_PUSH=1        commit and tag locally, publish the manual into the
#                    local website clone, but push nothing (dry run)
#   NO_DOCS=1        do not publish the manual
# Variables of tools/publish_docs.sh (PAGES_REPO, ...) are passed on.
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE="${RELEASE_REMOTE:-origin}"
RELEASE_BRANCH="${RELEASE_BRANCH:-main}"
NO_PUSH="${NO_PUSH:-0}"
NO_DOCS="${NO_DOCS:-0}"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }
repo() { git -C "${ROOT_DIR}" "$@"; }

case "${1:-}" in
  -h|--help) sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"; exit 0 ;;
esac

VERSION="${1:-$(date +%Y).$(date +%-m)}"
[[ "${VERSION}" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]] \
  || die "version '${VERSION}' is not of the form YYYY.MM[.patch]"
TODAY="$(date +%Y-%m-%d)"

#------------------------------------------------------------------------------
# 1. Checks
#------------------------------------------------------------------------------
BRANCH="$(repo rev-parse --abbrev-ref HEAD)"
[[ "${BRANCH}" == "${RELEASE_BRANCH}" ]] \
  || die "releases are made from ${RELEASE_BRANCH}; ${BRANCH} is checked out"

[[ -z "$(repo status --porcelain --untracked-files=no)" ]] \
  || die "the working tree has uncommitted changes; commit or stash them first"

if repo rev-parse -q --verify "refs/tags/${VERSION}" > /dev/null; then
  die "tag ${VERSION} exists already; use a patch number, e.g. ${VERSION}.1"
fi

if ! ((NO_PUSH)); then
  info "Fetching ${REMOTE}"
  repo fetch --quiet --tags "${REMOTE}"
  if repo rev-parse -q --verify "refs/tags/${VERSION}" > /dev/null; then
    die "tag ${VERSION} exists on ${REMOTE}; use a patch number, e.g. ${VERSION}.1"
  fi
  [[ "$(repo rev-list --count "HEAD..${REMOTE}/${RELEASE_BRANCH}")" == 0 ]] \
    || die "${RELEASE_BRANCH} is behind ${REMOTE}/${RELEASE_BRANCH}; pull first"
fi

if ! ((NO_DOCS)); then
  command -v sphinx-build > /dev/null \
    || die "sphinx-build not found; install doc/requirements.txt (or set NO_DOCS=1)"
fi

#------------------------------------------------------------------------------
# 2. Set the version and commit
#------------------------------------------------------------------------------
info "Setting version ${VERSION}"
sed -i "s/^__version__ *= *\"[^\"]*\"/__version__ = \"${VERSION}\"/" \
    "${ROOT_DIR}/pyfem/__init__.py"
grep -q "^__version__ = \"${VERSION}\"" "${ROOT_DIR}/pyfem/__init__.py" \
  || die "could not set the version in pyfem/__init__.py"

if [[ -f "${ROOT_DIR}/CITATION.cff" ]]; then
  sed -i -e "s/^version: .*/version: ${VERSION}/" \
         -e "s/^date-released: .*/date-released: ${TODAY}/" \
         "${ROOT_DIR}/CITATION.cff"
fi

repo add pyfem/__init__.py CITATION.cff
if repo diff --cached --quiet; then
  info "Version is already ${VERSION}; no release commit needed"
else
  repo commit --quiet -m "Release ${VERSION}"
fi

#------------------------------------------------------------------------------
# 3. Tag
#------------------------------------------------------------------------------
info "Tagging ${VERSION}"
repo tag -a "${VERSION}" -m "PyFEM ${VERSION}"

#------------------------------------------------------------------------------
# 4. Push
#------------------------------------------------------------------------------
if ((NO_PUSH)); then
  info "NO_PUSH=1: not pushing ${RELEASE_BRANCH} and tag ${VERSION}"
else
  info "Pushing ${RELEASE_BRANCH} and tag ${VERSION} to ${REMOTE}"
  repo push --quiet "${REMOTE}" "${RELEASE_BRANCH}"
  repo push --quiet "${REMOTE}" "refs/tags/${VERSION}"
fi

#------------------------------------------------------------------------------
# 5. Publish the manual
#------------------------------------------------------------------------------
if ((NO_DOCS)); then
  info "NO_DOCS=1: not publishing the manual"
else
  NO_PUSH="${NO_PUSH}" "${ROOT_DIR}/tools/publish_docs.sh" release "${VERSION}"
fi

echo
echo "Released PyFEM ${VERSION} (tag ${VERSION}, commit $(repo rev-parse --short HEAD))."
