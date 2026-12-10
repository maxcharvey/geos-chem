#!/usr/bin/env bash
set -euo pipefail
this_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
geos_root=$(git -C "${this_dir}" rev-parse --show-toplevel)
test_tmp=$(mktemp -d)
trap 'rm -rf "${test_tmp}"' EXIT
{
    printf '%s\n' 'module BRC_Species_Mod' 'implicit none' 'contains'
    awk '
        /^  PURE FUNCTION BRC_REQUIRED_SPECIES_ERROR\(/ { copy=1 }
        copy { print }
        /^  END FUNCTION BRC_REQUIRED_SPECIES_ERROR$/ { found=1; exit }
        END { if (!found) exit 1 }
    ' "${geos_root}/GeosCore/brc_mod.F90"
    printf '%s\n' 'end module BRC_Species_Mod'
} > "${test_tmp}/required_species.F90"
"${FC:-gfortran}" -Wall -Wextra -fcheck=all \
    "${test_tmp}/required_species.F90" \
    "${this_dir}/brc_species_test.F90" \
    -J "${test_tmp}" -I "${test_tmp}" -o "${test_tmp}/brc_species_test"
"${test_tmp}/brc_species_test"
