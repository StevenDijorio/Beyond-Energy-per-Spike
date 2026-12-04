#!/usr/bin/env bash
# Prepare the simulator used by the spike-rate sweep in a dedicated Docker container.
# Usage: bash setup_toolchain.sh [directory-to-mount-at-/sweep] [container-name]
# Offline packages may be supplied through NGSPICE_DEB and QEMU_USER_DEB.
set -euo pipefail

workspace=$(cd "${1:-.}" && pwd -P)
container=${2:-besrour-sweep-442}
image='debian@sha256:ab3b3c8c5159eebfca4376430132d53c4d425f869c765ecbe47177a030da575d'
ng_hash='5854f6506e3e54e0553b687401a5d82aec82229c2c28a93b7eb37b6e079dda84'
ng_deb_hash='4d76721dd91416055b1088cfc58626d4db47b91afda7c73258c0968ba6e4d24e'
qemu_base='https://deb.debian.org/debian/pool/main/q/qemu/qemu-user_10.0.13+ds-0+deb13u1_'

verify_runtime() {
    local mounted
    mounted=$(docker inspect -f '{{range .Mounts}}{{if eq .Destination "/sweep"}}{{.Source}}{{end}}{{end}}' "$container")
    if [[ $mounted != "$workspace" ]]; then
        echo "Container $container mounts $mounted at /sweep. Select a distinct container name for $workspace." >&2
        return 1
    fi
    docker exec -e LC_ALL=C "$container" sh -ec '
        printf "%s  /usr/bin/ngspice\n" "$1" | sha256sum -c -
        test "$OMP_THREAD_LIMIT" = 1
        test -d "$SPICE_SCRIPTS"
        startup_files=$(ls -A "$SPICE_SCRIPTS")
        test -z "$startup_files"
        emulator=/opt/finfet-qemu/usr/bin/qemu-x86_64
        "$emulator" --version | grep -F "qemu-x86_64 version 10.0.13"
        "$emulator" -cpu Haswell-noTSX /usr/bin/ngspice --version | grep -F "ngspice-44.2 :"
    ' sh "$ng_hash"
}

if docker container inspect "$container" >/dev/null 2>&1; then
    verify_runtime
    exit 0
fi

case "$(docker info -f '{{.Architecture}}')" in
    aarch64|arm64)
        qemu_arch=arm64
        qemu_deb_hash='c73711af02b97cd5e2667e735d9c06890c57165517110ca4e646c95a7083158d' ;;
    x86_64|amd64)
        qemu_arch=amd64
        qemu_deb_hash='ca6ede739327a20ae5a3498230c8a3a9a072c586e131bc6bcc1201eb1725e336' ;;
    *) echo "This replay supports amd64 and arm64 Docker hosts." >&2; exit 1 ;;
esac
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

get_package() {
    local source=$1 url=$2 file=$3 digest=$4
    if [[ -n $source ]]; then
        cp "$source" "$scratch/$file"
    else
        curl -fsSL --retry 3 "$url" -o "$scratch/$file"
    fi
    (cd "$scratch" && printf '%s  %s\n' "$digest" "$file" | shasum -a 256 -c -)
}
get_package "${NGSPICE_DEB:-}" 'https://deb.debian.org/debian/pool/main/n/ngspice/ngspice_44.2+ds-1_amd64.deb' ngspice.deb "$ng_deb_hash"
get_package "${QEMU_USER_DEB:-}" "${qemu_base}${qemu_arch}.deb" qemu.deb "$qemu_deb_hash"

docker run -d --platform linux/amd64 --name "$container" \
    --mount "type=bind,source=$workspace,target=/sweep" \
    -e LC_ALL=C -e OMP_THREAD_LIMIT=1 -e SPICE_SCRIPTS=/opt/finfet-empty \
    "$image" sleep infinity
docker cp "$scratch/ngspice.deb" "$container:/tmp/ngspice.deb"
docker cp "$scratch/qemu.deb" "$container:/tmp/qemu.deb"
docker exec -e DEBIAN_FRONTEND=noninteractive "$container" sh -ec '
    mkdir -p /opt/finfet-empty /opt/finfet-qemu
    apt-get update -qq
    apt-get install -y --no-install-recommends /tmp/ngspice.deb
    dpkg-deb --fsys-tarfile /tmp/qemu.deb | tar xf - -C /opt/finfet-qemu ./usr/bin/qemu-x86_64
    rm /tmp/ngspice.deb /tmp/qemu.deb
'
verify_runtime
