#!/usr/bin/env bash
# ============================================================================
# Particle Radical Diffusion Simulator (v2) — macOS / Linux Installer
# Usage: ./install.sh
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "=================================================================="
echo " Particle Radical Diffusion Simulator — Unix Setup"
echo "=================================================================="

if ! command -v julia >/dev/null 2>&1; then
    if [ -x "$HOME/.juliaup/bin/julia" ]; then
        export PATH="$HOME/.juliaup/bin:$PATH"
    fi
fi

if ! command -v julia >/dev/null 2>&1; then
    echo "[INFO] Julia was not found on PATH."
    if command -v curl >/dev/null 2>&1; then
        echo "[INFO] Installing Julia via official Juliaup installer..."
        curl -fsSL https://install.julialang.org | sh -s -- -y
        export PATH="$HOME/.juliaup/bin:$PATH"
    else
        echo "[ERROR] Julia is not installed and 'curl' is unavailable." >&2
        echo "        Please install Julia 1.10+ from https://julialang.org/downloads/ and re-run ./install.sh." >&2
        exit 1
    fi
fi

if ! command -v julia >/dev/null 2>&1; then
    echo "[ERROR] Julia could not be located on PATH after installation." >&2
    echo "        Restart your shell or add ~/.juliaup/bin to PATH, then re-run ./install.sh." >&2
    exit 1
fi

echo "[INFO] Found Julia: $(command -v julia)"
echo ""

julia --threads=auto "$SCRIPT_DIR/install.jl"
