#!/usr/bin/env bash
# Install optional plotting packages for a manual checkout.
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

if ! command -v Rscript >/dev/null 2>&1; then
    echo "Rscript was not found. Install R for plotting, or use bash setup-conda-env.sh." >&2
    exit 1
fi

Rscript "$script_dir/install_r_packages.R"

if [[ -f "$script_dir/test_dataset.tar.gz" && ! -d "$script_dir/test_dataset" ]]; then
    tar -xzf "$script_dir/test_dataset.tar.gz" -C "$script_dir"
fi
echo "Plotting packages installed. Run python3 $script_dir/FeGenie.py -h for help."
