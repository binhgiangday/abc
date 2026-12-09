#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p potentials
potential=$(mktemp potentials/.CuNi.XXXXXX)
trap 'rm -f "$potential"' EXIT
curl --fail --silent --show-error --location \
  https://www.ctcms.nist.gov/potentials/Download/2013--Onat-B-Durukanoglu-S--Cu-Ni/2/CuNi_v2.eam.alloy \
  -o "$potential"
printf '%s  %s\n' a2ef04844c5a222a3f3487f05db9790bb8d67e225664d4d35d98c8bff1c59da7 "$potential" | sha256sum -c -
mv "$potential" potentials/CuNi_v2.eam.alloy
