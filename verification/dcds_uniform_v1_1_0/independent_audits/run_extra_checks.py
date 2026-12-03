#!/usr/bin/env python3
"""Rebuild and run the additional arithmetic and symbolic audits."""
from pathlib import Path
import subprocess,sys

root=Path(__file__).resolve().parent
arithmetic=root/'arithmetic'
commands=[
    (['gcc','-std=c11','-O3','-fPIC','-shared','-frounding-math','-ffp-contract=off','-fno-fast-math',
      'interval_core_original.c','-lm','-o','interval_core_original.so'],arithmetic),
    ([sys.executable,'independent_primitive_audit.py'],arithmetic),
    (['g++','-std=c++17','-O2','-frounding-math','-ffp-contract=off','-fno-fast-math',
      'fenv_binary64_test.cpp','-o','fenv_binary64_test'],root),
    ([str(root/'fenv_binary64_test')],root),
    ([sys.executable,'check_analytic_reductions.py'],root),
]
for command,cwd in commands:
    subprocess.run(command,cwd=cwd,check=True)
print('All additional checks passed.')
