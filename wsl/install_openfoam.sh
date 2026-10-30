#!/usr/bin/env bash
# =============================================================================
# install_openfoam.sh  --  Install OpenFOAM (ESI-OpenCFD release) in Ubuntu/WSL.
#
# Run INSIDE Ubuntu (WSL), from the project folder:
#     bash wsl/install_openfoam.sh
# It will ask for your Ubuntu password (because it uses sudo).
#
# Why the ESI version (openfoam.com)?  It keeps the classic solver names we use
# in this project -- buoyantSimpleFoam (steady) and buoyantPimpleFoam
# (transient) -- which are confirmed in the v2606 documentation. (The other
# OpenFOAM family, openfoam.org version 14, replaced them with
# "foamRun -solver fluid"; our case files would need different settings.)
#
# What it does:
#   1. Installs small helper tools (curl, ffmpeg for videos later, python3).
#   2. Adds the official OpenCFD package repository.
#   3. Installs the newest "openfoamXXXX-default" package it finds,
#      preferring openfoam2606-default (the release of June 2026).
#   4. Adds one line to ~/.bashrc so OpenFOAM loads in every new terminal.
#
# Run time: 5-20 minutes, mostly downloading (~1 GB). Needs ~3 GB of disk.
# =============================================================================
set -euo pipefail

PREFERRED="openfoam2606-default"

echo "=== Step 1: updating Ubuntu and installing helper tools ==="
sudo apt-get update
sudo apt-get install -y curl ca-certificates ffmpeg python3

echo "=== Step 2: adding the OpenCFD (openfoam.com) package repository ==="
# This is the official script from OpenCFD; it registers their apt repository.
# -f: fail loudly on a download error, -sS: quiet but show errors, -L: follow redirects
curl -fsSL https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo apt-get update

echo "=== Step 3: choosing and installing the OpenFOAM package ==="
# List every package called openfoamNNNN-default (NNNN = year+month, e.g. 2606)
available=$(apt-cache search --names-only '^openfoam[0-9]{4}-default$' | awk '{print $1}' | sort)
if [ -z "$available" ]; then
    echo "ERROR: no openfoamNNNN-default package found. Check your internet"
    echo "connection and that Step 2 printed no errors, then run this script again."
    exit 1
fi
echo "Packages available: $(echo "$available" | tr '\n' ' ')"
if echo "$available" | grep -qx "$PREFERRED"; then
    package="$PREFERRED"
else
    package=$(echo "$available" | tail -1)          # newest one
    echo "NOTE: $PREFERRED not found; installing the newest available: $package"
fi
sudo apt-get install -y "$package"

# The version number, e.g. "2606" from "openfoam2606-default"
version=$(echo "$package" | sed -E 's/openfoam([0-9]{4})-default/\1/')
bashrc_file="/usr/lib/openfoam/openfoam${version}/etc/bashrc"

echo "=== Step 4: loading OpenFOAM automatically in new terminals ==="
if [ ! -f "$bashrc_file" ]; then
    echo "ERROR: expected $bashrc_file but it is missing."
    exit 1
fi
line="source $bashrc_file"
# Add the line only once, even if this script is run twice
if ! grep -qxF "$line" "$HOME/.bashrc"; then
    echo "$line" >> "$HOME/.bashrc"
    echo "Added to ~/.bashrc: $line"
else
    echo "~/.bashrc already loads OpenFOAM"
fi

echo "=== Done. Installed $package ==="
echo "Next (from the Windows project folder, as in the README command list):"
echo "    wsl -d Ubuntu-24.04 bash wsl/s1_openfoam_smoke_test.sh"
echo "(The smoke test loads OpenFOAM by itself, so no new window is needed.)"
