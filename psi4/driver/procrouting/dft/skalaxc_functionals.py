#
# @BEGIN LICENSE
#
# Psi4: an open-source quantum chemistry software package
#
# Copyright (c) 2007-2026 The Psi4 Developers.
#
# The copyrights for code used from other parties are included in
# the corresponding files.
#
# This file is part of Psi4.
#
# Psi4 is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, version 3.
#
# Psi4 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License along
# with Psi4; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
#
# @END LICENSE
#

"""
List of learned functionals, evaluated from a TorchScript model file by SkalaXC
(DFT_XC_INTEGRATOR_PACKAGES SKALAXC, their default).

A definition carries a "skalaxc" block naming its model file in place of LibXC
x_functionals/c_functionals. The model file is not distributed with Psi4; SkalaXC looks
for it in SKALAXC_MODEL_DIR, else in its own model directory (which holds the models
below). These functionals are registered as methods only when Psi4 is built with
ENABLE_skalaxc.

Skala is defined with D3(BJ) dispersion: its training targets and published results
include it, with B3LYP parameters (the model file's expected_d3_settings is "b3lyp5"),
two-body only, as the skala package's PySCF interface applies by default. So the plain
and version-pinned names (Skala, Skala-1.1) carry D3(BJ), as does the explicit
Skala-1.1-D3BJ; the XC functional alone is Skala-1.1-noD3 (alias Skala-noD3). The
unversioned names follow the newest Skala model registered here.
"""

funcs = []

_skala_1_1_citation = '    G. Luise, C.-W. Huang, T. Vogels, et al., arXiv:2506.14665, 2025\n'

funcs.append({
    "name": "Skala-1.1-D3BJ",
    "alias": ["Skala-1.1", "Skala", "Skala-D3BJ"],
    "skalaxc": {
        "model": "skala-1.1.fun",
    },
    "dispersion": {
        "type": "d3bj2b",
        "params": {
            "s6": 1.000,
            "s8": 1.9889,
            "a1": 0.3981,
            "a2": 4.4211,
        },
        "citation": '    S. Grimme, S. Ehrlich, L. Goerigk, J. Comput. Chem., 32, 1456, 2011 (B3LYP parameters)\n',
    },
    "description": '    Skala 1.1 Learned Meta-GGA-Level XC Functional with D3(BJ) Dispersion\n',
    "citation": _skala_1_1_citation,
    "doi": "10.48550/arXiv.2506.14665",
})

funcs.append({
    "name": "Skala-1.1-noD3",
    "alias": ["Skala-noD3"],
    "skalaxc": {
        "model": "skala-1.1.fun",
    },
    "description": '    Skala 1.1 Learned Meta-GGA-Level XC Functional without its D3(BJ) Dispersion\n',
    "citation": _skala_1_1_citation,
    "doi": "10.48550/arXiv.2506.14665",
})

# TorchScript models of traditional functionals shipped with SkalaXC. They track the LibXC
#   functionals closely but not exactly (float32 parameters, density clamping, autograd
#   potentials), so they get their own names rather than shadowing LibXC PBE and TPSS.
funcs.append({
    "name": "OneDFT-PBE",
    "skalaxc": {
        "model": "pbe.fun",
    },
    "description": '    PBE GGA Exchange-Correlation Functional, SkalaXC Model\n',
    "citation": '    J. P. Perdew et al., Phys. Rev. Lett., 77, 3865, 1996\n',
    "doi": "10.1103/PhysRevLett.77.3865",
})

funcs.append({
    "name": "OneDFT-TPSS",
    "skalaxc": {
        "model": "tpss.fun",
    },
    "description": '    TPSS Meta-GGA Exchange-Correlation Functional, SkalaXC Model\n',
    "citation": '    J. Tao et al., Phys. Rev. Lett., 91, 146401, 2003\n',
    "doi": "10.1103/PhysRevLett.91.146401",
})

functional_list = {}
for functional in funcs:
    functional_list[functional["name"].lower()] = functional
