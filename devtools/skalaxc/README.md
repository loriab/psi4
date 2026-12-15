# SkalaXC prototypes

Standalone checks (outside psi4's build) that SkalaXC from https://github.com/microsoft/skala
(`SkalaXC/` subdirectory, v0.1.0) reproduces psi4's XC numbers, and that it can be loaded at runtime
with `dlopen` so that psi4 need not link libtorch.

* `dump.py` — runs psi4 UKS H2O+ / cc-pVDZ (cartesian) on a 99/590 Mura/unpruned/Stratmann GauXC grid and
  writes `system.txt` (atoms; shells as `l pure nprim center` + exps + coefs; nbf; Ps=Da+Db, Pz=Da-Db
  column-major). Needs a psi4 built with GauXC OneDFT (for the `onedft-pbe` reference value).
* `smoke.cpp` — reads `system.txt`, evaluates EXC/VXC/EXC gradient through SkalaXC's C++ API. Linked.
* `dlproto.cpp` — same through SkalaXC's C API, with every entry point resolved by `dlsym`. Compiled against
  the C headers only; `ldd dlproto` shows neither libskalaxc nor libtorch. Prints whether libtorch is mapped
  before/after the `dlopen`.

```bash
cmake -S <skala>/SkalaXC -B skx-build -GNinja -DSKALAXC_BUILD_FORTRAN=OFF -DSKALAXC_ENABLE_HDF5=OFF \
      -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_INSTALL_PREFIX=skx-install
cmake --build skx-build --target install
cmake -S devtools/skalaxc -B proto-build -DCMAKE_PREFIX_PATH="skx-install;$CONDA_PREFIX"
cmake --build proto-build
python devtools/skalaxc/dump.py                       # -> system.txt
proto-build/smoke   system.txt PBE TPSS LDA skx-install/share/skalaxc/skala_models/skala-1.1.fun
proto-build/dlproto skx-install/lib/libskalaxc.so system.txt PBE TPSS LDA
```

Results (Dec 2026, same psi4 PBE density): SkalaXC PBE EXC -8.8537171462 vs psi4/GauXC-OneDFT -8.8537171473;
TPSS -8.9479512667; LDA -7.7594991079; skala-1.1 -8.8959592205. `dlproto` matches `smoke` to all digits.
A bad library path fails catchably ("cannot load SkalaXC: ..."). Not yet demonstrated: library present but
libtorch absent (the installed libskalaxc carries an absolute RPATH to the env's lib).
