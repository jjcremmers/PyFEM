#!/usr/bin/env bash
#==============================================================================
# make_release.sh — make a PyFEM release
#
# Usage:
#
#   ./make_release.sh [--force] [<version>]
#
# <version> has the form YYYY.MM (for example 2026.12) and defaults to the
# current year and month. A second release in the same month gets a patch
# number: 2026.12.1.
#
# --force overrides an existing release: the tag <version> is moved to the
# current commit of main and force-pushed, and the workflow replaces the
# published manual of that release. Use it to correct a release, e.g.
#   ./make_release.sh --force 2026.12
#
# The script:
#
#   1. checks that the working tree is clean, that main is checked out and
#      up to date with origin, and that the tag does not exist yet (unless
#      --force is given);
#   2. sets the version in pyfem/__init__.py and CITATION.cff and commits
#      this as "Release <version>";
#   3. creates the annotated tag <version> (with --force: replaces it);
#   4. pushes main and the tag to origin.
#
# Pushing the tag starts the workflow .github/workflows/publish-docs.yml,
# which publishes the manual of the release permanently at
# https://jjcremmers.github.io/PyFEM/<version>/ and adds it to the landing
# page https://jjcremmers.github.io/PyFEM/. The push of main refreshes
# https://jjcremmers.github.io/PyFEM/latest/.
#
# Environment overrides:
#   RELEASE_REMOTE   remote to push the commit and tag to (default: origin)
#   RELEASE_BRANCH   branch to release from               (default: main)
#   NO_PUSH=1        commit and tag locally, but push nothing (dry run)
#   FORCE=1          same as --force
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE="${RELEASE_REMOTE:-origin}"
RELEASE_BRANCH="${RELEASE_BRANCH:-main}"
NO_PUSH="${NO_PUSH:-0}"
FORCE="${FORCE:-0}"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }
repo() { git -C "${ROOT_DIR}" "$@"; }

VERSION=""
for arg in "$@"; do
  case "${arg}" in
    -h|--help) sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"; exit 0 ;;
    -f|--force) FORCE=1 ;;
    -*) die "unknown option ${arg} (see --help)" ;;
    *) [[ -z "${VERSION}" ]] || die "more than one version given"
       VERSION="${arg}" ;;
  esac
done
VERSION="${VERSION:-$(date +%Y).$(date +%-m)}"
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

tag_exists() { repo rev-parse -q --verify "refs/tags/${VERSION}" > /dev/null; }
EXISTS_HINT="use a patch number, e.g. ${VERSION}.1, or --force to override ${VERSION}"

if tag_exists && ! ((FORCE)); then
  die "tag ${VERSION} exists already; ${EXISTS_HINT}"
fi

if ! ((NO_PUSH)); then
  info "Fetching ${REMOTE}"
  if ((FORCE)); then
    # The local tag is replaced below; take the remote one if it differs.
    repo fetch --quiet --tags --force "${REMOTE}"
  else
    repo fetch --quiet --tags "${REMOTE}"
  fi
  if tag_exists && ! ((FORCE)); then
    die "tag ${VERSION} exists on ${REMOTE}; ${EXISTS_HINT}"
  fi
  [[ "$(repo rev-list --count "HEAD..${REMOTE}/${RELEASE_BRANCH}")" == 0 ]] \
    || die "${RELEASE_BRANCH} is behind ${REMOTE}/${RELEASE_BRANCH}; pull first"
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
OLD_TAG=""
if tag_exists; then
  OLD_TAG="$(repo rev-parse --short "${VERSION}^{commit}")"
  info "Overriding release ${VERSION} (was commit ${OLD_TAG})"
fi
info "Tagging ${VERSION}"
repo tag -a -f "${VERSION}" -m "PyFEM ${VERSION}" > /dev/null

#------------------------------------------------------------------------------
# 4. Push
#------------------------------------------------------------------------------
if ((NO_PUSH)); then
  info "NO_PUSH=1: not pushing ${RELEASE_BRANCH} and tag ${VERSION}"
else
  info "Pushing ${RELEASE_BRANCH} and tag ${VERSION} to ${REMOTE}"
  repo push --quiet "${REMOTE}" "${RELEASE_BRANCH}"
  if ((FORCE)); then
    repo push --quiet --force "${REMOTE}" "refs/tags/${VERSION}"
  else
    repo push --quiet "${REMOTE}" "refs/tags/${VERSION}"
  fi
fi

echo
if [[ -n "${OLD_TAG}" ]]; then
  echo "Overrode PyFEM ${VERSION}: tag ${VERSION} moved from ${OLD_TAG} to $(repo rev-parse --short HEAD)."
else
  echo "Released PyFEM ${VERSION} (tag ${VERSION}, commit $(repo rev-parse --short HEAD))."
fi
if ! ((NO_PUSH)); then
  echo "The workflow publish-docs publishes the manual in a few minutes at"
  echo "  https://jjcremmers.github.io/PyFEM/${VERSION}/"
  echo "Progress: https://github.com/jjcremmers/PyFEM/actions/workflows/publish-docs.yml"
fi
