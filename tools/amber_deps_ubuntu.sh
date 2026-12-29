#!/usr/bin/env bash
# Optional local build tools on Ubuntu 22.04 x86-64. Assumes GNU and OpenBLAS.
set -eo pipefail
source /etc/os-release
[[ $ID == ubuntu && $VERSION_ID == 22.04 && $(dpkg --print-architecture) == amd64 ]] || { echo 'Requires Ubuntu 22.04 amd64' >&2; exit 2; }
dir=${1:?Pass a new absolute directory}
[[ $dir == /* && ! -e $dir && $dir != *[[:space:]]* ]] || exit 2
mkdir "$dir"
cd "$dir"
apt download cmake cmake-data bison flex m4 libbz2-dev librhash0 libjsoncpp25 libarchive13 libuv1 libreadline-dev libarpack2-dev libarpack2 libfftw3-dev libfftw3-double3
sha256sum ./*.deb > SHA256SUMS
for pkg in ./*.deb; do dpkg-deb -x "$pkg" root; done
printf 'dep=%q\n' "$dir/root/usr" > env.sh
cat >> env.sh <<'ENV'
export PATH="$dep/bin:$PATH" BISON_PKGDATADIR="$dep/share/bison" M4="$dep/bin/m4"
export LD_LIBRARY_PATH="$dep/lib/x86_64-linux-gnu:${LD_LIBRARY_PATH:-}"
export CMAKE_PREFIX_PATH="$dep:${CMAKE_PREFIX_PATH:-}"
export CPATH="$dep/include:${CPATH:-}" LIBRARY_PATH="$dep/lib/x86_64-linux-gnu:${LIBRARY_PATH:-}"
ENV
source env.sh
cmake --version
bison --version
flex --version
echo "source $dir/env.sh"
