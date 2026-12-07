#!/bin/sh
# Initialize external package repositories on demand (shared by CMake,
# Autotools, and manual offline preparation).
#
# Usage:
#   initialize_external_repos.sh                  # initialize all recorded submodules
#   initialize_external_repos.sh --all            # initialize all recorded submodules
#   initialize_external_repos.sh --core           # initialize core submodules only
#   initialize_external_repos.sh <pkg> [<pkg>...] # initialize specified submodule(s)

set -eu

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
TOPDIR=$(cd "${SCRIPT_DIR}/.." && pwd)
COMMIT_HASH_FILE="${SCRIPT_DIR}/submodule_commit_hash_records"
CORE_COMPONENTS="devxlib mbd wannier90"

usage() {
  cat <<EOF
Usage: $(basename "$0") [--all | --core | <component> ...]

Options:
  --all          Initialize all submodules listed in submodule_commit_hash_records (default)
  --core         Initialize core submodules only (${CORE_COMPONENTS})
  -h, --help     Show this help message
EOF
}

if [ ! -f "${COMMIT_HASH_FILE}" ]; then
  echo "ERROR: Failed to find ${COMMIT_HASH_FILE}." >&2
  exit 1
fi

require_git() {
  if ! command -v git >/dev/null 2>&1; then
    echo "ERROR: 'git' not found in PATH. Please install git or pre-populate external/." >&2
    exit 1
  fi
}

is_dir_nonempty() {
  [ -d "$1" ] && [ -n "$(ls -A "$1" 2>/dev/null)" ]
}

# Return 0 if the submodule has uncommitted changes or is on a local branch
# (not detached HEAD), so automatic updates never clobber developer work.
has_local_work() {
  _dir=$1
  if [ -n "$(git -C "${_dir}" status --porcelain 2>/dev/null || true)" ]; then
    echo "WARNING: '${SUBMODULE_NAME}' has uncommitted local changes; skipping automatic update." >&2
    return 0
  fi
  _branch=$(git -C "${_dir}" symbolic-ref -q --short HEAD 2>/dev/null || true)
  if [ -n "${_branch}" ]; then
    echo "WARNING: '${SUBMODULE_NAME}' is on local branch '${_branch}' (recorded: ${RECORD_HASH}); skipping automatic update." >&2
    return 0
  fi
  return 1
}

init_component() {
  SUBMODULE_NAME=$1
  SUBMODULE_REL="external/${SUBMODULE_NAME}"
  SUBMODULE_DIR="${SCRIPT_DIR}/${SUBMODULE_NAME}"

  RECORD_HASH=$(awk -v name="${SUBMODULE_NAME}" '$2 == name { print $1; exit }' "${COMMIT_HASH_FILE}")
  if [ -z "${RECORD_HASH}" ]; then
    echo "ERROR: Unknown external component '${SUBMODULE_NAME}' (not in ${COMMIT_HASH_FILE})." >&2
    exit 1
  fi

  # Case 1: Pre-populated source directory without .git (e.g. bundled release tarball)
  if is_dir_nonempty "${SUBMODULE_DIR}" && [ ! -e "${SUBMODULE_DIR}/.git" ]; then
    echo "External component '${SUBMODULE_NAME}' already populated at ${SUBMODULE_DIR} (no .git); skipping fetch."
    return 0
  fi

  # Case 2: Git checkout of QE (TOPDIR/.git exists)
  if [ -e "${TOPDIR}/.git" ]; then
    if [ -e "${SUBMODULE_DIR}/.git" ] && command -v git >/dev/null 2>&1; then
      CURRENT_HASH=$(git -C "${SUBMODULE_DIR}" rev-parse HEAD 2>/dev/null || true)
      if [ "${CURRENT_HASH}" = "${RECORD_HASH}" ]; then
        echo "Submodule '${SUBMODULE_NAME}' is already at recorded commit ${RECORD_HASH}."
        return 0
      fi
      if has_local_work "${SUBMODULE_DIR}"; then
        return 0
      fi
    fi

    require_git
    echo "Initializing submodule '${SUBMODULE_NAME}' via git submodule update..."
    if ! git -C "${TOPDIR}" submodule update --init --depth 1 -- "${SUBMODULE_REL}"; then
      echo "ERROR: Failed to initialize submodule '${SUBMODULE_REL}'." >&2
      echo "  If building without internet access, pre-populate via 'git clone --recursive'" >&2
      echo "  or run 'external/initialize_external_repos.sh --core' on an online machine" >&2
      echo "  and transfer the external/ directory (or use -DQE_<PKG>_INTERNAL=OFF)." >&2
      exit 1
    fi
    return 0
  fi

  # Case 3: Tarball checkout (no TOPDIR/.git)
  if [ -e "${SUBMODULE_DIR}/.git" ]; then
    require_git
    CURRENT_HASH=$(git -C "${SUBMODULE_DIR}" rev-parse HEAD 2>/dev/null || true)
    if [ "${CURRENT_HASH}" = "${RECORD_HASH}" ]; then
      echo "External component '${SUBMODULE_NAME}' is already at recorded commit ${RECORD_HASH}."
      return 0
    fi
    if has_local_work "${SUBMODULE_DIR}"; then
      return 0
    fi
    echo "Updating '${SUBMODULE_NAME}' from ${CURRENT_HASH} to ${RECORD_HASH}..."
    if ! ( git -C "${SUBMODULE_DIR}" fetch --depth 1 origin "${RECORD_HASH}" && \
           git -C "${SUBMODULE_DIR}" checkout -q --detach FETCH_HEAD ); then
      echo "ERROR: Could not update '${SUBMODULE_NAME}' to ${RECORD_HASH}." >&2
      echo "  If building without internet access, remove ${SUBMODULE_REL}, run" >&2
      echo "  'external/initialize_external_repos.sh ${SUBMODULE_NAME}' on an online machine," >&2
      echo "  and transfer the directory (or use -DQE_<PKG>_INTERNAL=OFF)." >&2
      exit 1
    fi
    return 0
  fi

  # Empty or missing directory in a tarball checkout: shallow-fetch the recorded commit
  require_git
  SUBMODULE_URL=$(git config --file "${TOPDIR}/.gitmodules" --get "submodule.${SUBMODULE_REL}.url" || true)
  if [ -z "${SUBMODULE_URL}" ]; then
    echo "ERROR: Failed to read URL for '${SUBMODULE_REL}' from ${TOPDIR}/.gitmodules." >&2
    exit 1
  fi

  echo "Cloning ${SUBMODULE_URL} (${RECORD_HASH}) into ${SUBMODULE_DIR}..."
  git init "${SUBMODULE_DIR}"
  git -C "${SUBMODULE_DIR}" remote add origin "${SUBMODULE_URL}"
  if ! git -C "${SUBMODULE_DIR}" fetch --depth 1 origin "${RECORD_HASH}"; then
    rm -rf "${SUBMODULE_DIR}/.git"
    echo "ERROR: git fetch failed for '${SUBMODULE_NAME}'!" >&2
    echo "  Ensure ${SUBMODULE_DIR} is empty before retrying." >&2
    echo "  If building without internet access, run 'external/initialize_external_repos.sh'" >&2
    echo "  on an online machine and transfer external/ (or use -DQE_<PKG>_INTERNAL=OFF)." >&2
    exit 1
  fi
  git -C "${SUBMODULE_DIR}" checkout -q --detach FETCH_HEAD
}

COMPONENTS=""
if [ "$#" -eq 0 ]; then
  COMPONENTS=$(awk '{print $2}' "${COMMIT_HASH_FILE}")
else
  for arg in "$@"; do
    case "${arg}" in
      -h|--help)
        usage
        exit 0
        ;;
      --all)
        COMPONENTS="${COMPONENTS} $(awk '{print $2}' "${COMMIT_HASH_FILE}")"
        ;;
      --core)
        COMPONENTS="${COMPONENTS} ${CORE_COMPONENTS}"
        ;;
      -*)
        echo "ERROR: Unknown option '${arg}'." >&2
        usage >&2
        exit 1
        ;;
      *)
        COMPONENTS="${COMPONENTS} ${arg}"
        ;;
    esac
  done
fi

for component in ${COMPONENTS}; do
  init_component "${component}"
done
