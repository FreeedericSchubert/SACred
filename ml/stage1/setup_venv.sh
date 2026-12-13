#!/bin/bash
# One-time setup on the Curta login node, in ~/sac_dft/mace_test (on /home). Modules first: PyTorch 2.1.2 (CUDA) and
# ASE 3.23.0, same 2023a toolchain. No MACE/e3nn/matscipy module exists, so a small venv on top adds mace-torch 0.3.16
# (as used for the v2 evaluation). torch, numpy and ase pinned to the module versions so pip keeps them.
# mace-torch 0.3.16 expects torch >= 2.3; run_test.py adds the one missing function (torch.compiler.is_compiling).
set -e
cd ~/sac_dft/mace_test
module purge
module load PyTorch/2.1.2-foss-2023a-CUDA-12.1.1 ASE/3.23.0-gfbf-2023a
python -m venv --system-site-packages venv
source venv/bin/activate
# the module packages show up as 'pkg @ file://...' in pip freeze, so pin from the imported versions
python -c "import torch, numpy, ase; print('torch==' + torch.__version__.split('+')[0]); print('numpy==' + numpy.__version__); print('ase==' + ase.__version__)" > constraints.txt
cat constraints.txt
pip install --no-cache-dir -c constraints.txt "mace-torch==0.3.16"
python -c "import torch, mace, ase; print('torch', torch.__version__, 'mace', mace.__version__, 'ase', ase.__version__, ase.__file__)"
