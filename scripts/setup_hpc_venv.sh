#!/bin/bash
# Setup Python virtual environment on HPC for QSP simulation processing
#
# This script creates a virtual environment in ~/qspio_venv and installs
# required packages for Parquet I/O and test statistics derivation.
#
# Usage:
#   bash scripts/setup_hpc_venv.sh

set -e  # Exit on error

VENV_DIR="$HOME/qspio_venv"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"

echo "🐍 Setting up Python virtual environment for QSP on HPC"
echo "   Location: $VENV_DIR"

# Check if venv already exists
if [ -d "$VENV_DIR" ]; then
    echo "   ✓ Virtual environment already exists"
    echo "   → Will update packages if needed"
else
    echo "   → Creating new virtual environment..."
    python3 -m venv "$VENV_DIR"
    echo "   ✓ Virtual environment created"
fi

# Activate venv
source "$VENV_DIR/bin/activate"

# Upgrade pip
echo "   → Upgrading pip..."
pip install --upgrade pip --quiet

# Install requirements
echo "   → Installing required packages..."
if [ -f "$PROJECT_ROOT/requirements_hpc.txt" ]; then
    pip install -r "$PROJECT_ROOT/requirements_hpc.txt" --quiet
    echo "   ✓ Packages installed"
else
    echo "   ⚠️  requirements_hpc.txt not found, installing manually..."
    pip install numpy pandas pyarrow scipy --quiet
    echo "   ✓ Packages installed"
fi

# Verify installation
echo ""
echo "🔍 Verifying installation..."
python3 -c "import numpy, pandas, pyarrow, scipy; print('   ✓ All packages imported successfully')"

echo ""
echo "✅ HPC Python environment ready!"
echo ""
echo "To use this environment:"
echo "   source $VENV_DIR/bin/activate"
