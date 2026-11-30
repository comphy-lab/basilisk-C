#!/bin/zsh
# tested on MacOS only. Let us know if you find issues running with Linux by opening an issue. 
# modify using https://basilisk.fr/src/INSTALL 
# ensures that we are always using the latest version of basilisk

# Check for flags
HARD_RESET=false
LOCAL_BVIEW=false
COMPHY_BVIEW=false

# Get the directory where this script is located
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$SCRIPT_DIR"
if [[ -f "$SCRIPT_DIR/scripts/comphy-patch-contract.sh" ]]; then
    # shellcheck source=scripts/comphy-patch-contract.sh
    . "$SCRIPT_DIR/scripts/comphy-patch-contract.sh"
fi
# A standalone download (curl -O, or the docs generators) has no scripts/
# directory. Fall back to an embedded copy of the shared contract so the
# installer stays self-contained; tests/test-comphy-patch-contract.sh keeps
# the copy byte-identical to the shared file.
if ! type comphy_patch_skip_reason >/dev/null 2>&1; then
# >>> embedded comphy-patch-contract (generated; must match scripts/comphy-patch-contract.sh)
comphy_require_exclusive_bview_flags() {
  local apply_local="${1:-false}"
  local apply_comphy="${2:-false}"
  if [[ "$apply_local" == "true" && "$apply_comphy" == "true" ]]; then
    printf '%s\n' "Error: --local-bview and --comphy-bview are mutually exclusive." >&2
    printf '%s\n' "       --comphy-bview supersedes --local-bview; use one or the other." >&2
    return 1
  fi
  return 0
}

comphy_is_optional_bview_patch() {
  local patch_name="$1"
  [[ "$patch_name" == *"-local-bview.patch" || "$patch_name" == *"-comphy-bview.patch" ]]
}

# Print a skip reason on stdout and return 0 when the patch must not be
# applied/packaged for the requested flags. Return 1 when the patch should
# be applied.
comphy_patch_skip_reason() {
  local patch_name="$1"
  local apply_local="${2:-false}"
  local apply_comphy="${3:-false}"

  if [[ "$patch_name" == *"-local-bview.patch" && "$apply_local" != "true" ]]; then
    printf '%s\n' "use --local-bview to apply"
    return 0
  fi
  if [[ "$patch_name" == *"-comphy-bview.patch" && "$apply_comphy" != "true" ]]; then
    printf '%s\n' "use --comphy-bview to apply"
    return 0
  fi
  if [[ "$patch_name" == *"-macos-"* && "${OSTYPE:-}" != darwin* ]]; then
    printf '%s\n' "macOS-specific patch"
    return 0
  fi
  return 1
}

# Return 0 when a release tarball for platform (mac|linux) should include
# this patch file. Optional bview patches are never packaged.
comphy_release_include_patch() {
  local platform="$1"
  local patch_name="$2"

  if [[ "$patch_name" == *"-local-bview.patch" || "$patch_name" == *"-comphy-bview.patch" ]]; then
    return 1
  fi
  if [[ "$platform" == "linux" && "$patch_name" == *"-macos-"* ]]; then
    return 1
  fi
  return 0
}
# <<< embedded comphy-patch-contract
fi

for arg in "$@"; do
    case "$arg" in
        --hard)
            HARD_RESET=true
            ;;
        --local-bview)
            LOCAL_BVIEW=true
            ;;
        --comphy-bview)
            COMPHY_BVIEW=true
            ;;
    esac
done

if type comphy_require_exclusive_bview_flags >/dev/null 2>&1; then
    if ! comphy_require_exclusive_bview_flags "$LOCAL_BVIEW" "$COMPHY_BVIEW"; then
        exit 1
    fi
elif [[ "$LOCAL_BVIEW" == true && "$COMPHY_BVIEW" == true ]]; then
    echo "Error: --local-bview and --comphy-bview are mutually exclusive." >&2
    echo "       --comphy-bview supersedes --local-bview; use one or the other." >&2
    exit 1
fi

PROJECT_CONFIG="$REPO_ROOT/.project_config"
BASILISK_DIR="$REPO_ROOT/basilisk"
BASILISK_SRC_DIR="$BASILISK_DIR/src"
PATCHES_DIR="$REPO_ROOT/patches"

# Function to check prerequisites
check_prerequisites() {
    local missing_tools=()
    local found_tools=()

    echo "Checking prerequisites..."
    echo ""

    # Check for make
    if ! command -v make > /dev/null 2>&1; then
        missing_tools+=("make")
    else
        found_tools+=("make")
        echo "\033[0;32m✓ make is installed\033[0m"
    fi

    # Check for darcs
    if ! command -v darcs > /dev/null 2>&1; then
        missing_tools+=("darcs")
    else
        found_tools+=("darcs")
        echo "\033[0;32m✓ darcs is installed\033[0m"
    fi

    # Check for gcc
    if ! command -v gcc > /dev/null 2>&1; then
        missing_tools+=("gcc")
    else
        found_tools+=("gcc")
        echo "\033[0;32m✓ gcc is installed\033[0m"
    fi

    echo ""

    if [[ ${#missing_tools[@]} -gt 0 ]]; then
        echo "\033[0;31mError: Missing required tools: ${missing_tools[*]}\033[0m"
        echo ""

        if [[ "$OSTYPE" == "darwin"* ]]; then
            # macOS installation instructions
            for tool in "${missing_tools[@]}"; do
                case "$tool" in
                    "make")
                        echo "To install make:"
                        echo "  xcode-select --install"
                        echo ""
                        ;;
                    "darcs")
                        echo "To install darcs:"
                        echo "  brew install darcs"
                        echo ""
                        ;;
                    "gcc")
                        echo "To install gcc:"
                        echo "  xcode-select --install"
                        echo ""
                        ;;
                esac
            done
        else
            # Linux installation instructions
            for tool in "${missing_tools[@]}"; do
                case "$tool" in
                    "make")
                        echo "To install make on Linux:"
                        echo "  Ubuntu/Debian: sudo apt-get install build-essential"
                        echo "  RHEL/CentOS: sudo yum groupinstall 'Development Tools'"
                        echo ""
                        ;;
                    "darcs")
                        echo "To install darcs:"
                        echo "  Visit https://darcs.net/ for installation instructions"
                        echo ""
                        ;;
                    "gcc")
                        echo "To install gcc on Linux:"
                        echo "  Ubuntu/Debian: sudo apt-get install build-essential"
                        echo "  RHEL/CentOS: sudo yum groupinstall 'Development Tools'"
                        echo ""
                        ;;
                esac
            done
        fi

        echo "Please install the missing tools and try again."
        exit 1
    else
        echo "\033[0;32m✅ All prerequisites are satisfied!\033[0m"
        echo ""
    fi
}

# Function to install basilisk
install_basilisk() {
    if ! darcs clone https://basilisk.fr/basilisk "$BASILISK_DIR"; then
        echo "\033[0;31mError: Failed to clone basilisk into $BASILISK_DIR\033[0m"
        exit 1
    fi
    if ! cd "$BASILISK_DIR"; then
        echo "\033[0;31mError: Failed to change directory to $BASILISK_DIR\033[0m"
        exit 1
    fi

    # Apply comphy-lab patches
    # Checks for local patches/ directory first, falls back to GitHub if not available
    echo "\033[0;36mApplying comphy-lab patches...\033[0m"
    local patch_failed=false

    if [[ -d "$PATCHES_DIR" ]]; then
        # Use local patches (useful for HPC/offline environments)
        echo "\033[0;36mUsing local patches from: $PATCHES_DIR\033[0m"

        # Get list of patch files sorted by name (YYYY-MM-DD format ensures chronological order)
        local patch_files
        patch_files=()
        if [[ -d "$PATCHES_DIR" ]]; then
            while IFS= read -r patch_file; do
                patch_files+=("$patch_file")
            done < <(find -L "$PATCHES_DIR" -maxdepth 1 -name '*.patch' ! -name '.*' \( -type f -o -type l \) | sort)
        fi

        if [[ ${#patch_files[@]} -eq 0 ]]; then
            echo "\033[0;33mWarning: No patches found in $PATCHES_DIR\033[0m"
        else
            for patch_file in "${patch_files[@]}"; do
                local patch_name=$(basename "$patch_file")

                local skip_reason
                if skip_reason="$(comphy_patch_skip_reason "$patch_name" "$LOCAL_BVIEW" "$COMPHY_BVIEW")"; then
                    echo "  Skipping $patch_name ($skip_reason)"
                    continue
                fi

                echo "  Applying $patch_name..."
                if patch -p1 < "$patch_file"; then
                    echo "  \033[0;32m✓ Successfully applied $patch_name\033[0m"
                else
                    echo "  \033[0;31m✗ Failed to apply $patch_name\033[0m"
                    patch_failed=true
                fi
            done
        fi
    else
        # Fall back to downloading patches from GitHub (requires internet)
        echo "\033[0;36mNo local patches/ directory found, downloading from GitHub...\033[0m"
        echo "\033[0;33mNote: Internet connection required. For offline use, include patches/ directory.\033[0m"

        # Create temp directory for patches
        mkdir -p .patches_temp

        # GitHub URLs for patches
        PATCHES_URL="https://api.github.com/repos/comphy-lab/basilisk-C/contents/patches"
        RAW_BASE_URL="https://raw.githubusercontent.com/comphy-lab/basilisk-C/main/patches"

        # Get list of patch files (sorted by name which gives chronological order due to YYYY-MM-DD format)
        # Check the request before parsing: a failed or rate-limited listing would
        # otherwise parse to "no patches" and the build would go ahead unpatched.
        if PATCH_LISTING="$(curl -fsSL "$PATCHES_URL")"; then
            PATCH_FILES=$(printf '%s\n' "$PATCH_LISTING" | grep -o '"name": "[^"]*\.patch"' | sed 's/"name": "//;s/"//' | sort)
        else
            echo "Error: could not list patches from $PATCHES_URL (network, rate limit or bad ref)" >&2
            PATCH_FILES=""
            patch_failed=true
        fi

        if [[ -z "$PATCH_FILES" ]]; then
            echo "\033[0;33mWarning: No patches found or unable to fetch patch list (check internet connection)\033[0m"
        else
            # Download and apply each patch
            while read -r patch_file; do
                if [[ -n "$patch_file" ]]; then
                    local skip_reason
                    if skip_reason="$(comphy_patch_skip_reason "$patch_file" "$LOCAL_BVIEW" "$COMPHY_BVIEW")"; then
                        echo "  Skipping $patch_file ($skip_reason)"
                        continue
                    fi
                    echo "  Downloading $patch_file..."
                    if curl -s -f "$RAW_BASE_URL/$patch_file" -o ".patches_temp/$patch_file"; then
                        echo "  Applying $patch_file..."
                        if patch -p1 < ".patches_temp/$patch_file"; then
                            echo "  \033[0;32m✓ Successfully applied $patch_file\033[0m"
                        else
                            echo "  \033[0;31m✗ Failed to apply $patch_file\033[0m"
                            patch_failed=true
                        fi
                    else
                        echo "  \033[0;31m✗ Failed to download $patch_file\033[0m"
                        patch_failed=true
                    fi
                fi
            done <<< "$PATCH_FILES"
        fi

        # Clean up
        rm -rf .patches_temp
    fi

    echo ""

    if [[ "$patch_failed" == true ]]; then
        echo "\033[0;31mError: Failed to apply comphy-lab patches in $BASILISK_DIR\033[0m"
        rm -rf "$BASILISK_DIR"  # unpatched tree: force a clean reinstall on retry
        exit 1
    fi

    if ! cd "$BASILISK_SRC_DIR"; then
        echo "\033[0;31mError: Failed to change directory to $BASILISK_SRC_DIR\033[0m"
        exit 1
    fi

    if [[ "$OSTYPE" == "darwin"* ]]; then
        echo "Using MacOS"
        ln -s config.osx config
    else
        echo "Using Linux"
        ln -s config.gcc config
    fi
    if ! make -k; then
        echo "\033[0;33mBootstrap build reported errors; retrying with the generated dependencies...\033[0m"
    fi
    if ! make; then
        echo "\033[0;31mError: make failed in $BASILISK_SRC_DIR\033[0m"
        exit 1
    fi
}

# Check prerequisites first
check_prerequisites

# Remove project config always
rm -rf "$PROJECT_CONFIG"

# Check if basilisk needs to be installed
if [[ "$HARD_RESET" == true ]] || [[ ! -d "$BASILISK_DIR" ]]; then
    echo "Installing basilisk..."
    rm -rf "$BASILISK_DIR"
    install_basilisk
else
    echo "Using existing basilisk installation..."
    if [[ ! -d "$BASILISK_SRC_DIR" ]]; then
        echo "\033[0;31mError: Missing $BASILISK_SRC_DIR. Run with --hard to reinstall.\033[0m"
        exit 1
    fi
    if ! cd "$BASILISK_SRC_DIR"; then
        echo "\033[0;31mError: Failed to change directory to $BASILISK_SRC_DIR\033[0m"
        exit 1
    fi
fi

# Setup environment variables
if [[ ! -d "$BASILISK_SRC_DIR" ]]; then
    echo "\033[0;31mError: Expected $BASILISK_SRC_DIR to exist before writing .project_config\033[0m"
    exit 1
fi
{
    printf 'export BASILISK=%q\n' "$BASILISK_SRC_DIR"
    cat <<'EOF'

if [ ! -d "$BASILISK" ]; then
  echo "Error: BASILISK directory not found: $BASILISK" >&2
  return 1 2>/dev/null || exit 1
fi

# Ensure the repo-installed Basilisk takes precedence, without duplicating PATH
_PATH=":$PATH:"
_PATH="${_PATH//:$BASILISK:/:}"
_PATH="${_PATH#:}"
_PATH="${_PATH%:}"
export PATH="$BASILISK${_PATH:+:$_PATH}"
unset _PATH

# Refresh command lookup cache (best-effort)
hash -r 2>/dev/null || true
rehash 2>/dev/null || true
EOF
} > "$PROJECT_CONFIG"

source "$PROJECT_CONFIG"

# Check if qcc is working properly
printf '\nChecking qcc installation...\n'
qcc_path="$(command -v qcc 2>/dev/null || true)"
if [[ -z "$qcc_path" ]]; then
    echo "\033[0;31mError: qcc not found on PATH after sourcing .project_config\033[0m"
    exit 1
fi
if [[ "$qcc_path" != /* ]]; then
    echo "\033[0;31mError: qcc resolves to a non-path ('$qcc_path'). This is likely an alias/function.\033[0m"
    exit 1
fi
if [[ "$qcc_path" != "$BASILISK/"* ]]; then
    echo "\033[0;31mError: qcc resolves to '$qcc_path' but expected it under '$BASILISK/'.\033[0m"
    echo "\033[0;31mThis usually means a global Basilisk install is taking precedence.\033[0m"
    exit 1
fi
if ! qcc --version > /dev/null 2>&1; then
    echo "\033[0;31mError: qcc is not working properly.\033[0m"
    echo "Please ensure you have Xcode Command Line Tools installed."
    echo "You can install them by running: xcode-select --install"
    echo "For more details, visit: http://basilisk.fr/src/INSTALL"
    exit 1
else
    echo "\033[0;32mqcc is properly installed.\033[0m"
    qcc --version
fi
