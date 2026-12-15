import sys, numpy as np, psi4
psi4.set_output_file("dump.out", False)
mol = psi4.geometry("""
1 2
O
H 1 1.0
H 1 1.0 2 101.5
symmetry c1
""")
psi4.set_options({"basis": "cc-pvdz", "puream": False, "reference": "uks", "d_convergence": 10,
                  "dft_xc_integrator_packages": ["gauxc"], "dft_radial_points": 99, "dft_spherical_points": 590,
                  "gauxc_radial_scheme": "MURA", "gauxc_pruning_scheme": "NONE", "gauxc_nuclear_scheme": "STRATMANN"})
out = {}
for name in ["onedft-pbe", "onedft-tpss"]:
    e, wfn = psi4.energy(name, return_wfn=True)
    out[name] = wfn.get_energies("XC")
    if name == "onedft-pbe":
        Da, Db = wfn.Da().np, wfn.Db().np
        bs = wfn.basisset()
with open("system.txt", "w") as f:
    f.write(f"{mol.natom()}\n")
    for i in range(mol.natom()):
        f.write(f"{mol.true_atomic_number(i)} {mol.x(i):.17g} {mol.y(i):.17g} {mol.z(i):.17g}\n")
    f.write(f"{bs.nshell()}\n")
    for s in range(bs.nshell()):
        sh = bs.shell(s); c = [mol.x(sh.ncenter), mol.y(sh.ncenter), mol.z(sh.ncenter)]
        f.write(f"{sh.am} {int(not sh.is_cartesian)} {sh.nprimitive} {c[0]:.17g} {c[1]:.17g} {c[2]:.17g}\n")
        f.write(" ".join(f"{sh.exp(p):.17g}" for p in range(sh.nprimitive)) + "\n")
        f.write(" ".join(f"{sh.coef(p):.17g}" for p in range(sh.nprimitive)) + "\n")
    nbf = Da.shape[0]
    f.write(f"{nbf}\n")
    for M in (Da + Db, Da - Db):   # Ps, Pz
        f.write(" ".join(f"{v:.17g}" for v in M.flatten(order="F")) + "\n")
for k, v in out.items():
    print(f"psi4-gauxc {k} EXC {v:.10f} (on own SCF density; pbe density dumped)")
# psi4-gauxc TPSS on the PBE density, for a like-for-like check
psi4.set_options({"maxiter": 1, "fail_on_maxiter": False, "guess": "read"})
