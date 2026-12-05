#!/usr/bin/env bash
# Install dependencies, then expose THIS checkout in a dedicated environment.
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
env_name="${FEGENIE_ENV_NAME:-fegenie}"

if ! command -v conda >/dev/null 2>&1; then
    echo "conda was not found. Install Conda and initialize your shell before running this script." >&2
    exit 1
fi

# Keep channel settings local to this command; no changes to the user's global configuration.
conda create --name "$env_name" --yes --override-channels --strict-channel-priority \
    -c conda-forge -c bioconda \
    'python>=3.10' hmmer diamond prodigal blast metabat2 gtotree \
    r-base r-ggpubr r-ggplot2 r-reshape r-reshape2 r-argparse r-ggdendro r-pvclust

# A symlink lets resource discovery follow the script back to this checkout.
# Activation happens in the user's shell, not in this child shell.
conda run --no-capture-output --name "$env_name" python -c '
from pathlib import Path
import sys
root = Path(sys.argv[1]).resolve()
launcher = Path(sys.prefix) / "bin" / "FeGenie.py"
if launcher.exists() or launcher.is_symlink():
    if launcher.resolve() != root / "FeGenie.py":
        raise SystemExit("Refusing to overwrite another FeGenie installation: " + str(launcher))
else:
    launcher.symlink_to(root / "FeGenie.py")
' "$script_dir"

if [[ -f "$script_dir/test_dataset.tar.gz" && ! -d "$script_dir/test_dataset" ]]; then
    tar -xzf "$script_dir/test_dataset.tar.gz" -C "$script_dir"
fi
echo "Setup complete. Keep this checkout in place, then run:"
echo "  conda activate $env_name"
echo "  FeGenie.py -h"
