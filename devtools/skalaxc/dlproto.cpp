// Prototype: use SkalaXC through its C API, loaded with dlopen at runtime. Not linked against libskalaxc or libtorch.
#include <skalaxc/skalaxc.h>
#include <dlfcn.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#define SKALAXC_FUNCS(X)                                                                        \
    X(skalaxc_version) X(skalaxc_last_error_message)                                            \
    X(skalaxc_runtime_environment_create) X(skalaxc_runtime_environment_destroy)                \
    X(skalaxc_molecule_from_arrays) X(skalaxc_molecule_destroy)                                 \
    X(skalaxc_basisset_create) X(skalaxc_basisset_add_shell) X(skalaxc_basisset_nbf)            \
    X(skalaxc_basisset_destroy) X(skalaxc_grid_settings_default) X(skalaxc_molgrid_create_default) \
    X(skalaxc_molgrid_destroy) X(skalaxc_load_balancer_create) X(skalaxc_load_balancer_destroy) \
    X(skalaxc_molecular_weights_create) X(skalaxc_molecular_weights_modify_weights)             \
    X(skalaxc_molecular_weights_destroy) X(skalaxc_functional_create) X(skalaxc_functional_destroy) \
    X(skalaxc_xc_integrator_create) X(skalaxc_xc_integrator_destroy)                            \
    X(skalaxc_xc_integrator_eval_exc_vxc_uks) X(skalaxc_xc_integrator_eval_exc_grad_uks)

struct SkalaXCApi {
    void* handle = nullptr;
#define DECL(f) decltype(&::f) f = nullptr;
    SKALAXC_FUNCS(DECL)
#undef DECL
    explicit SkalaXCApi(const std::string& path) {
        handle = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!handle) throw std::runtime_error(std::string("cannot load SkalaXC: ") + dlerror());
#define LOAD(f)                                                                                 \
        f = reinterpret_cast<decltype(f)>(dlsym(handle, #f));                                   \
        if (!f) throw std::runtime_error("SkalaXC library lacks symbol " #f);
        SKALAXC_FUNCS(LOAD)
#undef LOAD
    }
    void check(skalaxc_status_t s, const char* what) const {
        if (s != SKALAXC_SUCCESS) throw std::runtime_error(std::string(what) + ": " + skalaxc_last_error_message());
    }
};

static bool torch_mapped() {
    std::ifstream maps("/proc/self/maps"); std::string line;
    while (std::getline(maps, line)) if (line.find("libtorch_cpu") != std::string::npos) return true;
    return false;
}

int main(int argc, char** argv) try {
    std::printf("libtorch mapped before dlopen: %s\n", torch_mapped() ? "yes" : "no");
    SkalaXCApi api(argv[1]);
    std::printf("loaded SkalaXC %s; libtorch mapped now: %s\n", api.skalaxc_version(), torch_mapped() ? "yes" : "no");

    std::ifstream in(argv[2]);
    int natom; in >> natom;
    std::vector<int64_t> Z(natom); std::vector<double> xyz(3 * natom);
    for (int i = 0; i < natom; ++i) in >> Z[i] >> xyz[3*i] >> xyz[3*i+1] >> xyz[3*i+2];
    skalaxc_molecule_t mol; api.check(api.skalaxc_molecule_from_arrays(natom, Z.data(), xyz.data(), &mol), "molecule");
    int nsh; in >> nsh;
    skalaxc_basisset_t basis; api.check(api.skalaxc_basisset_create(&basis), "basis");
    for (int s = 0; s < nsh; ++s) {
        int l, pure, np; double O[3]; in >> l >> pure >> np >> O[0] >> O[1] >> O[2];
        std::vector<double> a(np), c(np);
        for (auto& v : a) in >> v;
        for (auto& v : c) in >> v;
        api.check(api.skalaxc_basisset_add_shell(basis, l, pure, O, np, a.data(), c.data(), 0), "shell");
    }
    long nbf; in >> nbf;
    std::vector<double> Ps(nbf * nbf), Pz(nbf * nbf);
    for (auto& v : Ps) in >> v;
    for (auto& v : Pz) in >> v;

    skalaxc_runtime_environment_t rt; api.check(api.skalaxc_runtime_environment_create(&rt), "runtime");
    skalaxc_grid_settings_t gs; api.skalaxc_grid_settings_default(&gs);
    gs.pruning = SkalaXC_PruningScheme_Unpruned; gs.batch_size = 512;
    gs.radial_quad = SkalaXC_RadialQuad_MuraKnowles; gs.atomic_grid = SkalaXC_AtomicGridSizeDefault_UltraFineGrid;
    for (int m = 3; m < argc; ++m) {
        skalaxc_molgrid_t mg; api.check(api.skalaxc_molgrid_create_default(mol, &gs, &mg), "molgrid");
        skalaxc_load_balancer_t lb; api.check(api.skalaxc_load_balancer_create(SkalaXC_ExecutionSpace_Host, rt, mol, mg, basis, &lb), "lb");
        skalaxc_molecular_weights_t mw; api.check(api.skalaxc_molecular_weights_create(SkalaXC_ExecutionSpace_Host, SkalaXC_XCWeightAlg_SSF, &mw), "mw");
        api.check(api.skalaxc_molecular_weights_modify_weights(mw, lb), "modify_weights");
        skalaxc_functional_t fn; api.check(api.skalaxc_functional_create(argv[m], &fn), "functional");
        skalaxc_xc_integrator_t xc; api.check(api.skalaxc_xc_integrator_create(SkalaXC_ExecutionSpace_Host, fn, lb, &xc), "integrator");
        std::vector<double> Vs(nbf * nbf), Vz(nbf * nbf), g(3 * natom); double exc;
        api.check(api.skalaxc_xc_integrator_eval_exc_vxc_uks(xc, Ps.data(), Pz.data(), Vs.data(), Vz.data(), &exc), "exc_vxc");
        api.check(api.skalaxc_xc_integrator_eval_exc_grad_uks(xc, Ps.data(), Pz.data(), g.data()), "grad");
        std::printf("dlopen %-6s EXC %.10f  grad[0..2] %.3e %.3e %.3e\n", argv[m], exc, g[0], g[1], g[2]);
        api.skalaxc_xc_integrator_destroy(xc); api.skalaxc_functional_destroy(fn); api.skalaxc_molecular_weights_destroy(mw);
        api.skalaxc_load_balancer_destroy(lb); api.skalaxc_molgrid_destroy(mg);
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "graceful failure: %s\n", e.what());
    return 3;
}
