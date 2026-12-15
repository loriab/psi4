#include <skalaxc/skalaxc.hpp>
#include <Eigen/Core>
#include <cstdio>
#include <fstream>
#include <string>
using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
int main(int argc, char** argv) {
  std::ifstream in(argv[1]);
  int natom; in >> natom;
  SkalaXC::Molecule mol;
  for (int i = 0; i < natom; ++i) { long Z; double x, y, z; in >> Z >> x >> y >> z;
    mol.emplace_back(SkalaXC::AtomicNumber(Z), x, y, z); }
  int nsh; in >> nsh;
  SkalaXC::BasisSet<double> basis;
  for (int s = 0; s < nsh; ++s) {
    int l, pure, np; std::array<double,3> O; in >> l >> pure >> np >> O[0] >> O[1] >> O[2];
    SkalaXC::Shell<double>::prim_array a{}, c{};
    for (int p = 0; p < np; ++p) in >> a[p];
    for (int p = 0; p < np; ++p) in >> c[p];
    basis.emplace_back(SkalaXC::PrimSize(np), SkalaXC::AngularMomentum(l), SkalaXC::SphericalType(pure), a, c, O, false);
  }
  long nbf; in >> nbf;
  Matrix Ps(nbf, nbf), Pz(nbf, nbf);
  for (long k = 0; k < nbf*nbf; ++k) in >> Ps.data()[k];
  for (long k = 0; k < nbf*nbf; ++k) in >> Pz.data()[k];
  SkalaXC::RuntimeEnvironment rt;
  for (int m = 2; m < argc; ++m) {
    auto mg = SkalaXC::MolGridFactory::create_default_molgrid(mol, SkalaXC::PruningScheme::Unpruned,
        SkalaXC::BatchSize(512), SkalaXC::RadialQuad::MuraKnowles, SkalaXC::AtomicGridSizeDefault::UltraFineGrid);
    auto lb = SkalaXC::LoadBalancerFactory(SkalaXC::ExecutionSpace::Host).get_instance(rt, mol, mg, basis);
    auto mw = SkalaXC::MolecularWeightsFactory(SkalaXC::ExecutionSpace::Host, "Default", SkalaXC::MolecularWeightsSettings{}).get_instance();
    mw.modify_weights(lb);
    auto integ = SkalaXC::XCIntegratorFactory<Matrix>(SkalaXC::ExecutionSpace::Host).get_instance(SkalaXC::functional_type(argv[m]), lb);
    auto [exc, vs, vz] = integ.eval_exc_vxc(Ps, Pz);
    auto g = integ.eval_exc_grad(Ps, Pz);
    std::printf("skalaxc %-14s EXC %.10f  |Vs| %.6e  grad[0..2] %.3e %.3e %.3e\n", argv[m], exc, vs.norm(), g[0], g[1], g[2]);
  }
}
