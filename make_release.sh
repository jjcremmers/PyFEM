#!/usr/bin/env bash
#==============================================================================
# make_release.sh — schedule a PyFEM release
#
# Usage:
#
#   ./make_release.sh [--force] [<version>]    schedule a release
#   ./make_release.sh --cancel                 cancel a scheduled release
#
# <version> has the form YYYY.MM (for example 2026.12) and defaults to the
# current year and month. A second release in the same month gets a patch
# number: 2026.12.1.
#
# The script does not commit, tag or push. It schedules the release:
#
#   1. it writes the file .release with the version;
#   2. it sets the version in pyfem/__init__.py and CITATION.cff;
#   3. it stages these three files (git add).
#
# The release is made by the workflow .github/workflows/publish-docs.yml on
# the next push to main whose commits change .release. That workflow
#
#   - publishes the manual of the pushed commit at
#     https://jjcremmers.github.io/PyFEM/latest/  (it does so on every push);
#   - tags the pushed commit with <version> and pushes the tag;
#   - publishes the manual of the release permanently at
#     https://jjcremmers.github.io/PyFEM/<version>/ and adds it to the
#     list of versions at https://jorisremmers.com/pyfem/versions/.
#
# So: run this script, commit (the staged files are included in the commit)
# and push. A push that does not change .release only updates latest/.
#
# --force overrides an existing release: the workflow moves the tag
# <version> to the pushed commit and replaces the published manual, e.g.
#   ./make_release.sh --force 2026.12
#
# --cancel removes a release that is scheduled but not yet committed: it
# restores .release and the version in pyfem/__init__.py and CITATION.cff
# to their committed state.
#
# Environment overrides:
#   RELEASE_REMOTE   remote whose tags are checked (default: origin)
#   RELEASE_BRANCH   branch releases are made from (default: main)
#   FORCE=1          same as --force
#==============================================================================

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE="${RELEASE_REMOTE:-origin}"
RELEASE_BRANCH="${RELEASE_BRANCH:-main}"
FORCE="${FORCE:-0}"
CANCEL=0
MARKER=".release"
INIT="pyfem/__init__.py"
CFF="CITATION.cff"

die()  { echo "error: $*" >&2; exit 1; }
info() { echo "==> $*"; }
repo() { git -C "${ROOT_DIR}" "$@"; }

VERSION=""
for arg in "$@"; do
  case "${arg}" in
    -h|--help) sed -n '2,/^#====/{s/^# \{0,1\}//;/^====/d;p}' "${BASH_SOURCE[0]}"; exit 0 ;;
    -f|--force) FORCE=1 ;;
    --cancel) CANCEL=1 ;;
    -*) die "unknown option ${arg} (see --help)" ;;
    *) [[ -z "${VERSION}" ]] || die "more than one version given"
       VERSION="${arg}" ;;
  esac
done

set_version() {   # $1 = version for __init__.py and CITATION.cff
  sed -i "s/^__version__ *= *\"[^\"]*\"/__version__ = \"$1\"/" "${ROOT_DIR}/${INIT}"
  grep -q "^__version__ = \"$1\"" "${ROOT_DIR}/${INIT}" \
    || die "could not set the version in ${INIT}"
  if [[ -f "${ROOT_DIR}/${CFF}" ]]; then
    sed -i "s/^version: .*/version: $1/" "${ROOT_DIR}/${CFF}"
  fi
}

#------------------------------------------------------------------------------
# --cancel
#------------------------------------------------------------------------------
if ((CANCEL)); then
  [[ -z "${VERSION}" ]] || die "--cancel takes no version"
  if repo cat-file -e "HEAD:${MARKER}" 2>/dev/null \
     && repo diff --quiet HEAD -- "${MARKER}"; then
    die "no release is scheduled in the working tree (${MARKER} is unchanged).
A scheduled release that is committed but not pushed can be undone with
git reset; once pushed, the workflow has made it."
  fi
  if ! repo cat-file -e "HEAD:${MARKER}" 2>/dev/null && [[ ! -e "${ROOT_DIR}/${MARKER}" ]]; then
    die "no release is scheduled (there is no ${MARKER})"
  fi
  info "Cancelling the scheduled release"
  # Restore the committed version in place, so that other edits in these
  # files are kept.
  OLD_VERSION="$(repo show "HEAD:${INIT}" | sed -n 's/^__version__ *= *"\([^"]*\)".*/\1/p')"
  set_version "${OLD_VERSION}"
  if repo cat-file -e "HEAD:${CFF}" 2>/dev/null; then
    OLD_DATE="$(repo show "HEAD:${CFF}" | sed -n 's/^date-released: *//p')"
    sed -i "s/^date-released: .*/date-released: ${OLD_DATE}/" "${ROOT_DIR}/${CFF}"
  fi
  if repo cat-file -e "HEAD:${MARKER}" 2>/dev/null; then
    repo restore --staged --worktree --source=HEAD -- "${MARKER}"
  else
    repo rm --cached --quiet --ignore-unmatch -- "${MARKER}"
    rm -f "${ROOT_DIR}/${MARKER}"
  fi
  repo add -- "${INIT}" "${CFF}"
  info "Restored version ${OLD_VERSION}; no release is scheduled."
  exit 0
fi

#------------------------------------------------------------------------------
# Checks
#------------------------------------------------------------------------------
VERSION="${VERSION:-$(date +%Y).$(date +%-m)}"
[[ "${VERSION}" =~ ^[0-9]{4}\.[0-9]{1,2}(\.[0-9]+)?$ ]] \
  || die "version '${VERSION}' is not of the form YYYY.MM[.patch]"

BRANCH="$(repo rev-parse --abbrev-ref HEAD)"
[[ "${BRANCH}" == "${RELEASE_BRANCH}" ]] \
  || die "releases are made from ${RELEASE_BRANCH}; ${BRANCH} is checked out"

HINT="use a patch number, e.g. ${VERSION}.1, or --force to override ${VERSION}"
if ! ((FORCE)); then
  if repo rev-parse -q --verify "refs/tags/${VERSION}" > /dev/null; then
    die "release ${VERSION} exists already (tag ${VERSION}); ${HINT}"
  fi
  if repo ls-remote --exit-code --tags "${REMOTE}" "refs/tags/${VERSION}" > /dev/null 2>&1; then
    die "release ${VERSION} exists on ${REMOTE} (tag ${VERSION}); ${HINT}"
  fi
fi

#------------------------------------------------------------------------------
# Schedule
#------------------------------------------------------------------------------
TODAY="$(date +%Y-%m-%d)"
if ((FORCE)); then FORCE_WORD=true; else FORCE_WORD=false; fi

cat > "${ROOT_DIR}/${MARKER}" <<EOF
# Release scheduled by make_release.sh. The workflow publish-docs makes the
# release on the next push to main that changes this file.
version: ${VERSION}
force: ${FORCE_WORD}
scheduled: $(date -u +%Y-%m-%dT%H:%M:%SZ)
EOF

set_version "${VERSION}"
if [[ -f "${ROOT_DIR}/${CFF}" ]]; then
  sed -i "s/^date-released: .*/date-released: ${TODAY}/" "${ROOT_DIR}/${CFF}"
fi

repo add -- "${MARKER}" "${INIT}" "${CFF}"

echo
if ((FORCE)); then
  echo "Release ${VERSION} is scheduled, overriding the existing ${VERSION}."
else
  echo "Release ${VERSION} is scheduled."
fi
echo "${MARKER}, ${INIT} and ${CFF} are staged. Commit and push to ${RELEASE_BRANCH};"
echo "the workflow publish-docs then tags the pushed commit ${VERSION} and publishes"
echo "  https://jjcremmers.github.io/PyFEM/${VERSION}/"
echo "Cancel before committing with: ./make_release.sh --cancel"
