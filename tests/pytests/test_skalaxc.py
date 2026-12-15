import os
import subprocess
import sys
from pathlib import Path

import pytest

import psi4

from addons import using, uusing

pytestmark = [pytest.mark.psi, pytest.mark.api]

# SkalaXC's ULTRAFINE preset (its default) is 99 radial (Mura-Knowles) x 590 spherical points, unpruned
MATCHING_INTERNAL_GRID = {
    "dft_radial_points": 99,
    "dft_spherical_points": 590,
    "dft_radial_scheme": "MURA",
    "dft_pruning_scheme": "NONE",
    "dft_nuclear_scheme": "STRATMANN",
}


@pytest.fixture
def h2o():
    return psi4.geometry("""
        0 1
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)


@pytest.fixture
def h2o_cation():
    return psi4.geometry("""
        1 2
        O
        H 1 1.0
        H 1 1.0 2 101.5
    """)


SKALA_D3 = ["skala", "skala-1.1", "skala-d3bj", "skala-1.1-d3bj"]
SKALA_NOD3 = ["skala-nod3", "skala-1.1-nod3"]


@pytest.mark.quick
def test_skalaxc_registration():
    """Learned functionals are methods only in a SkalaXC build; no TDDFT or Hessians (no XC kernel)."""
    from psi4.driver.procrouting.dft import functionals
    from psi4.driver.procrouting.proc_table import procedures

    available = psi4.addons("skalaxc")
    for name in SKALA_D3 + SKALA_NOD3 + ["onedft-pbe", "onedft-tpss"]:
        assert (name in procedures["energy"]) == available, name
        assert (name in procedures["gradient"]) == available, name
        assert "td-" + name not in procedures["energy"]
        assert name not in procedures["hessian"]

    # Skala is defined with D3(BJ), B3LYP parameters, two-body; the unversioned names follow the newest model
    with_d3 = functionals["skala-1.1-d3bj"]
    assert all(functionals[name] is with_d3 for name in SKALA_D3)
    assert with_d3["skalaxc"]["model"] == "skala-1.1.fun"
    assert with_d3["dispersion"]["type"] == "d3bj2b"
    assert with_d3["dispersion"]["params"] == {"s6": 1.0, "s8": 1.9889, "a1": 0.3981, "a2": 4.4211}
    without_d3 = functionals["skala-1.1-nod3"]
    assert functionals["skala-nod3"] is without_d3
    assert without_d3["skalaxc"]["model"] == "skala-1.1.fun"
    assert "dispersion" not in without_d3


@pytest.mark.quick
@uusing("skalaxc")
def test_skalaxc_is_default_for_learned(h2o):
    """A learned functional runs through SKALAXC without DFT_XC_INTEGRATOR_PACKAGES being set."""
    psi4.set_options({"basis": "sto-3g"})
    psi4.energy("onedft-pbe")
    psi4.core.flush_outfile()
    out = Path("pytest_output.dat").read_text(errors="replace")
    assert "=> SkalaXC Quadrature <=" in out
    assert "Model                  = pbe.fun" in out


@uusing("skalaxc")
def test_skalaxc_rejects_libxc_functional(h2o):
    psi4.set_options({"basis": "sto-3g", "dft_xc_integrator_packages": ["skalaxc"]})
    with pytest.raises(Exception, match="No DensityFunctionalIntegratorManager managed to initialize"):
        psi4.energy("pbe")
    psi4.core.flush_outfile()
    assert "SkalaXC evaluates only learned functionals" in Path("pytest_output.dat").read_text(errors="replace")


@uusing("skalaxc")
def test_skalaxc_missing_library():
    """An unloadable libskalaxc drops SKALAXC with a reason, not a crash. Run apart: a loaded library stays loaded."""
    script = """
import psi4
psi4.set_output_file("skalaxc_missing.out", False)
psi4.geometry("He")
psi4.set_options({"basis": "sto-3g"})
try:
    psi4.energy("onedft-pbe")
except Exception as e:
    print("RAISED", type(e).__name__)
"""
    env = {**os.environ, "PSI4_SKALAXC_LIBRARY": "/nonexistent/libskalaxc.so.0"}
    proc = subprocess.run([sys.executable, "-c", script], env=env, capture_output=True, text=True, timeout=300)
    assert "RAISED" in proc.stdout, proc.stdout + proc.stderr
    out = Path("skalaxc_missing.out").read_text(errors="replace")
    assert "SkalaXC: could not load libskalaxc" in out
    assert "/nonexistent/libskalaxc.so.0" in out


@pytest.mark.parametrize("functional", ["pbe", "tpss"])
@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o", id="uks-closed"),
    pytest.param("uks", "h2o_cation", id="uks-open"),
])
@uusing("skalaxc")
def test_skalaxc_energy_vs_libxc(functional, reference, mol, request):
    """SkalaXC's model of a functional tracks the LibXC functional on the same grid."""
    request.getfixturevalue(mol)
    psi4.set_options({"basis": "cc-pvdz", "reference": reference, "d_convergence": 8})
    e_skalaxc = psi4.energy(f"onedft-{functional}")
    psi4.set_options(MATCHING_INTERNAL_GRID)
    e_libxc = psi4.energy(functional)
    # float32 model parameters etc.; measured for H2O/cc-pVDZ PBE ~3.5e-6 Eh
    assert psi4.compare_values(e_libxc, e_skalaxc, 5, f"{reference} SkalaXC {functional} model vs LibXC")


@uusing("skalaxc")
def test_skalaxc_ldax_vs_libxc(h2o):
    """SkalaXC's ldax.fun is Slater exchange, so it must match LibXC LDA_X on the same grid to SCF precision."""
    libxc_x = {"name": "LibXC-X", "x_functionals": {"LDA_X": {}}, "c_functionals": {}}
    skalaxc_x = {"name": "SkalaXC-X", "skalaxc": {"model": "ldax.fun"}}
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "e_convergence": 10})
    e_skalaxc = psi4.energy("scf", dft_functional=skalaxc_x)
    psi4.set_options(MATCHING_INTERNAL_GRID)
    e_libxc = psi4.energy("scf", dft_functional=libxc_x)
    assert psi4.compare_values(e_libxc, e_skalaxc, "SkalaXC LDA-x vs LibXC LDA_X energy", atol=1.e-8)


@pytest.mark.parametrize("batch_size", [64, 4096])
@uusing("skalaxc")
@uusing("gauxc_cpu")
def test_skalaxc_ldax_gradient_vs_gauxc_libxc(batch_size):
    """Sharp check of the analytic gradient, grid-weight derivatives included: ldax.fun through SkalaXC against
    LibXC LDA_X through GauXC on the same grid (both analytic). Guards against the GauXC v1.1-r73+skala host OneDFT
    bug (per-point dE/dw misassigned between grid batches of an atom, ~1e-6 and batch-size dependent)."""
    psi4.geometry("0 1\nO\nH 1 1.0\nH 1 1.0 2 101.5\nsymmetry c1\n")
    libxc_x = {"name": "LibXC-X", "x_functionals": {"LDA_X": {}}, "c_functionals": {}}
    skalaxc_x = {"name": "SkalaXC-X", "skalaxc": {"model": "ldax.fun"}}
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "skalaxc_grid_batch_size": batch_size})
    e, wfn = psi4.energy("scf", dft_functional=skalaxc_x, return_wfn=True)
    g_skalaxc = psi4.gradient("scf", dft_functional=skalaxc_x, ref_wfn=wfn)
    psi4.set_options({
        "dft_xc_integrator_packages": ["gauxc"],
        "dft_radial_points": 99,
        "dft_spherical_points": 590,
        "gauxc_radial_scheme": "MURA",
        "gauxc_pruning_scheme": "NONE",
        "gauxc_nuclear_scheme": "STRATMANN",
    })
    e, wfn = psi4.energy("scf", dft_functional=libxc_x, return_wfn=True)
    g_libxc = psi4.gradient("scf", dft_functional=libxc_x, ref_wfn=wfn)
    # measured 1e-11
    assert psi4.compare_values(g_libxc, g_skalaxc, "SkalaXC LDA-x vs GauXC LibXC LDA_X gradient", atol=1.e-9)


@uusing("skalaxc")
def test_skalaxc_rks_matches_uks(h2o):
    """RKS enters SkalaXC's UKS-only API as Ds = 2 Da, Dz = 0, so must equal UKS on a closed shell."""
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10, "reference": "rks"})
    e_rks = psi4.energy("onedft-tpss")
    psi4.set_options({"reference": "uks"})
    e_uks = psi4.energy("onedft-tpss")
    assert psi4.compare_values(e_rks, e_uks, 9, "SkalaXC TPSS model RKS vs UKS")


@pytest.mark.parametrize("functional", ["pbe", "tpss"])
@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o_cation", id="uks"),
])
@pytest.mark.slow
@uusing("skalaxc")
def test_skalaxc_gradient(functional, reference, mol, request):
    """Analytic SkalaXC gradient (with grid-weight derivatives) against finite differences."""
    request.getfixturevalue(mol)
    psi4.set_options({"basis": "cc-pvdz", "reference": reference, "d_convergence": 10, "points": 5})
    analytic = psi4.gradient(f"onedft-{functional}")
    findif = psi4.gradient(f"onedft-{functional}", dertype=0)
    assert psi4.compare_values(findif, analytic, f"{reference} SkalaXC {functional} model gradient", atol=1.e-7)


# Synthetic model reading the nonlocal features Skala needs (grid and atomic coordinates, per-atom grid weights
#   and sizes). See test_skalaxc/make_nonlocal_test_model.py.
NONLOCAL = {
    "name": "SkalaXC-nonlocal-test",
    "skalaxc": {"model": str(Path(__file__).parent / "test_skalaxc" / "nonlocal_test.fun")},
}


@uusing("skalaxc")
def test_skalaxc_nonlocal_energy(h2o):
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10})
    e_rks = psi4.energy("scf", dft_functional=NONLOCAL)
    # regression value (ULTRAFINE); guards the feature plumbing (layout, units, atom ordering) against silent change
    assert psi4.compare_values(-76.4564800548, e_rks, "nonlocal model RKS energy", atol=1.e-6)
    psi4.set_options({"reference": "uks"})
    e_uks = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_rks, e_uks, "nonlocal model RKS vs UKS", atol=1.e-8)


@uusing("skalaxc")
def test_skalaxc_nonlocal_invariance():
    """Coordinate-dependent features must not depend on point-group symmetry, Psi4's frame, or placement."""
    psi4.set_options({"basis": "cc-pvdz", "d_convergence": 10})
    zmat = "0 1\nO\nH 1 1.0\nH 1 1.0 2 101.5\n"
    psi4.geometry(zmat)
    e_sym = psi4.energy("scf", dft_functional=NONLOCAL)
    psi4.geometry(zmat + "symmetry c1\n")
    e_c1 = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_sym, e_c1, "nonlocal model C2v vs C1", atol=1.e-8)
    placed = """
        0 1
        O 1.3 -0.7 2.1
        H 2.3 -0.7 2.1
        H 1.1 0.28 2.1
    """
    psi4.geometry(placed)
    e_reoriented = psi4.energy("scf", dft_functional=NONLOCAL)
    psi4.geometry(placed + "no_com\nno_reorient\n")
    e_placed = psi4.energy("scf", dft_functional=NONLOCAL)
    assert psi4.compare_values(e_reoriented, e_placed, "nonlocal model reoriented vs placed", atol=1.e-8)


@pytest.mark.parametrize("reference,mol", [
    pytest.param("rks", "h2o", id="rks"),
    pytest.param("uks", "h2o_cation", id="uks"),
])
@pytest.mark.slow
@uusing("skalaxc")
def test_skalaxc_nonlocal_gradient(reference, mol, request):
    """Analytic gradient, including derivatives through grid and atomic coordinates, against finite differences."""
    request.getfixturevalue(mol)
    psi4.set_options({
        "basis": "cc-pvdz",
        "reference": reference,
        "d_convergence": 10,
        "points": 5,
        "disp_size": 0.0025,  # the model's high derivatives leave ~2e-7 5-point error at the default 0.005
    })
    analytic = psi4.gradient("scf", dft_functional=NONLOCAL)
    findif = psi4.gradient("scf", dft_functional=NONLOCAL, dertype=0)
    assert psi4.compare_values(findif, analytic, f"{reference} nonlocal model gradient", atol=1.e-7)


@uusing("skalaxc")
@uusing("dftd3")
def test_skala_h2():
    """Skala itself, on a coarse grid to keep it affordable. Its D3(BJ) is B3LYP's."""
    from psi4.driver.procrouting.empirical_dispersion import EmpiricalDispersion

    mol = psi4.geometry("""
        0 1
        H
        H 1 0.74
    """)
    psi4.set_options({"basis": "def2-svp", "d_convergence": 8, "skalaxc_grid": "fine"})
    e = psi4.energy("skala")
    e_d3 = psi4.variable("DISPERSION CORRECTION ENERGY")
    e_b3lyp_d3 = EmpiricalDispersion(name_hint="b3lyp", level_hint="d3bj").compute_energy(mol)
    assert psi4.compare_values(e_b3lyp_d3, e_d3, "Skala D3(BJ) is B3LYP-D3(BJ)", atol=1.e-12)
    # regression value of the XC functional alone, SkalaXC 0.1.0, skala-1.1.fun
    assert psi4.compare_values(-1.1681979268, e - e_d3, "Skala H2/def2-SVP energy less D3", atol=1.e-6)


@pytest.mark.slow
@uusing("skalaxc")
@uusing("dftd3")
def test_skala_h2_gradient():
    psi4.geometry("""
        0 1
        H
        H 1 0.74
    """)
    # The analytic Skala gradient isn't the exact derivative of the discretized energy: vs finite differences it is
    #   off 2.4e-5 on FINE but 1.7e-7 on ULTRAFINE (and GauXC OneDFT's analytic gradient agrees with it to 1e-10)
    psi4.set_options({"basis": "def2-svp", "d_convergence": 10, "skalaxc_grid": "ultrafine", "points": 5})
    analytic = psi4.gradient("skala")
    findif = psi4.gradient("skala", dertype=0)
    assert psi4.compare_values(findif, analytic, "Skala H2 gradient", atol=1.e-6)
