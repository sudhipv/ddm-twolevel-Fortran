#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$PROJECT_ROOT"

rm -f *.msh
rm -f *.dat
rm -f *.mod
rm -f *.vtk
rm -f *.out
rm -f *.o
