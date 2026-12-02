#!/bin/sh
# Install the pinned validation tools into a local, disposable workspace.
set -eu
repo=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
work=${QUADTAIL_WORK:-"$repo/.work"}
mkdir -p "$work"
work=$(CDPATH= cd -- "$work" && pwd)
mkdir -p "$work/tmp" "$work/downloads" "$work/library"
export TMPDIR="$work/tmp"
export UV_CACHE_DIR="$work/uv-cache"
export UV_PYTHON_DOWNLOADS=never
export R_LIBS_USER="$work/library"
export PYTHONDONTWRITEBYTECODE=1

python=${QUADTAIL_BOOTSTRAP_PYTHON:-python3.13}
check_python() {
    "$1" -c 'import sys; assert sys.version_info[:3] == (3, 13, 14), "CPython 3.13.14 is required for the locked validation"'
}
check_python "$python"
Rscript --vanilla -e 'stopifnot(getRversion() == "4.5.2", as.character(packageVersion("mgcv")) == "1.9.3")'

fetch() {
    url=$1
    checksum=$2
    archive=$3
    if [ ! -f "$archive" ]; then
        if ! curl -q --fail --silent --show-error --location --retry 2 --max-time 90 \
            --output "$archive.part" "$url"; then
            [ "$#" -gt 3 ] || return 1
            curl -q --fail --silent --show-error --location --retry 2 --max-time 90 \
                --output "$archive.part" "$4"
        fi
        mv "$archive.part" "$archive"
    fi
    actual=$(shasum -a 256 "$archive")
    if [ "${actual%% *}" != "$checksum" ]; then
        printf 'SHA-256 mismatch for %s\n' "$archive" >&2
        exit 1
    fi
}

if [ ! -x "$work/venv/bin/python" ]; then
    uv venv --python "$(command -v "$python")" "$work/venv"
fi
check_python "$work/venv/bin/python"
uv pip install --only-binary :all: --python "$work/venv/bin/python" \
    --requirements "$repo/validation/requirements.txt"

if ! Rscript --vanilla -e 'stopifnot(as.character(packageVersion("CompQuadForm", lib.loc = Sys.getenv("R_LIBS_USER"))) == "1.4.4")' \
    > /dev/null 2>&1; then
    cqf="$work/downloads/CompQuadForm_1.4.4.tar.gz"
    fetch https://cran.r-project.org/src/contrib/CompQuadForm_1.4.4.tar.gz \
        84af2087bf7cd6dfb7aa9468fd88939267559f46c0dc7bea9d010314f42fa143 "$cqf" \
        https://cran.r-project.org/src/contrib/Archive/CompQuadForm/CompQuadForm_1.4.4.tar.gz
    R CMD INSTALL --library="$R_LIBS_USER" "$cqf"
fi

revision=13f3643008d5f3ac3f3f570eba408d2db9e7469c
if [ ! -x "$work/bach/bach" ]; then
    if [ ! -f "$work/gmp/lib/libgmpxx.a" ]; then
        gmp="$work/downloads/gmp-6.3.0.tar.xz"
        fetch https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz \
            a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898 "$gmp"
        tar -xf "$gmp" -C "$work"
        (cd "$work/gmp-6.3.0"
            ./configure --prefix="$work/gmp" --enable-cxx --enable-static --disable-shared
            MAKEFLAGS= make -j1
            MAKEFLAGS= make -j1 install
        ) > "$work/gmp-build.log" 2>&1 || {
            tail -n 40 "$work/gmp-build.log" >&2
            exit 1
        }
    fi
    bach="$work/downloads/BACH-$revision.tar.gz"
    fetch "https://codeload.github.com/haplotype/BACH/tar.gz/$revision" \
        3a2ba481e23910aea01cfa11953443160f54f94fdd922587c290e44ee447d29a "$bach"
    mkdir -p "$work/bach"
    tar -xf "$bach" --strip-components 1 -C "$work/bach"
    tar -xzf "$work/bach/src.tgz" -C "$work/bach"
    # The legacy BACH table collides with GMP 6.3.0's factorial template.
    perl -pi -e 's/\bfactorial(?=[.;\[])/bach_factorials/g' \
        "$work/bach/src/func.h" "$work/bach/src/func.cpp" "$work/bach/src/algebra.cpp"
    (cd "$work/bach"
        MAKEFLAGS= make -j1 -B "INC=-I\"$work/gmp/include\"" "LIB=-L\"$work/gmp/lib\""
    ) > "$work/bach-build.log" 2>&1 || {
        tail -n 40 "$work/bach-build.log" >&2
        exit 1
    }
fi
"$work/bach/bach" -i "$work/bach/test.input" -o "$work/bach/test.smoke-output" -c 6
awk 'NR > 1 && ($1 <= 0 || $1 >= 1) { failed = 1 }
     END { if (failed || NR != 4) exit 1 }' "$work/bach/test.smoke-output"
printf '%s\n' "R library at $R_LIBS_USER" \
    "Python at $work/venv/bin/python" "BACH at $work/bach/bach"
