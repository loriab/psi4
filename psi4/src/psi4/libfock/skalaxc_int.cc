/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#ifdef USING_skalaxc

#include "skalaxc_int.h"

#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/eigen_interface.h"
#include "psi4/libmints/molecule.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

// SkalaXC's C API, for its types and function prototypes only. Nothing from it is linked;
//   every entry point is resolved from the dlopen'd library.
#include <skalaxc/skalaxc.h>

#include <dlfcn.h>

#include <cstdlib>
#include <filesystem>
#include <mutex>
#include <sstream>
#include <unordered_map>

namespace psi {

namespace {

namespace fs = std::filesystem;

// clang-format off
#define PSI4_SKALAXC_FUNCS(X)                                                              \
    X(skalaxc_version) X(skalaxc_last_error_message)                                       \
    X(skalaxc_runtime_environment_create) X(skalaxc_runtime_environment_destroy)           \
    X(skalaxc_molecule_from_arrays) X(skalaxc_molecule_destroy)                            \
    X(skalaxc_basisset_create) X(skalaxc_basisset_add_shell) X(skalaxc_basisset_nbf)       \
    X(skalaxc_basisset_destroy)                                                            \
    X(skalaxc_grid_settings_default) X(skalaxc_molgrid_create_default)                     \
    X(skalaxc_molgrid_destroy)                                                             \
    X(skalaxc_load_balancer_create) X(skalaxc_load_balancer_destroy)                       \
    X(skalaxc_molecular_weights_create) X(skalaxc_molecular_weights_modify_weights)        \
    X(skalaxc_molecular_weights_destroy)                                                   \
    X(skalaxc_functional_create) X(skalaxc_functional_destroy)                             \
    X(skalaxc_xc_integrator_create) X(skalaxc_xc_integrator_destroy)                       \
    X(skalaxc_xc_integrator_eval_exc_vxc_uks) X(skalaxc_xc_integrator_eval_exc_grad_uks)
// clang-format on

/// The SkalaXC C API, resolved from a dlopen'd libskalaxc. Loaded once per process and never
///   unloaded (libtorch does not survive dlclose).
struct SkalaXCApi {
    std::string path;
    std::string version;
#define PSI4_SKALAXC_DECLARE(f) decltype(&::f) f = nullptr;
    PSI4_SKALAXC_FUNCS(PSI4_SKALAXC_DECLARE)
#undef PSI4_SKALAXC_DECLARE

    void check(skalaxc_status_t status, const std::string& what) const {
        if (status != SKALAXC_SUCCESS) throw PSIEXCEPTION("SkalaXC: " + what + " failed: " + skalaxc_last_error_message());
    }
};

#ifdef __APPLE__
constexpr const char* kLibraryName = "libskalaxc.0.dylib";
#else
constexpr const char* kLibraryName = "libskalaxc.so.0";
#endif

/// Libraries to try, in order: the SKALAXC_LIBRARY option, then the PSI4_SKALAXC_LIBRARY
///   environment variable (either alone, as the user's explicit choice), else the SkalaXC
///   Psi4 was built against, one beside Psi4's own library directory, and the loader's search.
std::vector<std::string> candidate_libraries(const std::string& user_path) {
    if (!user_path.empty()) return {user_path};
    if (const char* env = std::getenv("PSI4_SKALAXC_LIBRARY"); env != nullptr && env[0] != '\0') return {env};

    std::vector<std::string> candidates;
#ifdef PSI4_SKALAXC_LIBRARY_DEFAULT
    candidates.emplace_back(PSI4_SKALAXC_LIBRARY_DEFAULT);
#endif
    // psi4/core.*.so sits in <libdir>/psi4/, so a relocated stage or install has libskalaxc in <libdir>
    Dl_info info;
    if (dladdr(reinterpret_cast<const void*>(&candidate_libraries), &info) != 0 && info.dli_fname != nullptr) {
        std::error_code ec;
        auto libdir = fs::weakly_canonical(fs::path(info.dli_fname), ec).parent_path().parent_path();
        if (!ec) candidates.push_back((libdir / kLibraryName).string());
    }
    candidates.emplace_back(kLibraryName);
    return candidates;
}

std::mutex api_mutex;
SkalaXCApi* loaded_api = nullptr;

/// The SkalaXC API, loading libskalaxc on first call. Throws, naming every library tried and why
///   each failed, if none loads. A later call may name a different library only if none has loaded.
const SkalaXCApi& skalaxc_api(const std::string& user_path) {
    std::lock_guard<std::mutex> lock(api_mutex);
    if (loaded_api != nullptr) {
        if (!user_path.empty() && fs::path(user_path) != fs::path(loaded_api->path))
            outfile->Printf("  SkalaXC: library %s is already loaded; ignoring SKALAXC_LIBRARY %s\n",
                            loaded_api->path.c_str(), user_path.c_str());
        return *loaded_api;
    }

    std::ostringstream tried;
    for (const auto& candidate : candidate_libraries(user_path)) {
        // RTLD_LOCAL keeps libskalaxc's (and libtorch's) symbols out of the global namespace
        void* handle = dlopen(candidate.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (handle == nullptr) {
            tried << "\n    " << candidate << ": " << dlerror();
            continue;
        }
        auto api = std::make_unique<SkalaXCApi>();
        std::string missing;
#define PSI4_SKALAXC_RESOLVE(f)                                                       \
    api->f = reinterpret_cast<decltype(&::f)>(dlsym(handle, #f));                     \
    if (api->f == nullptr) missing += " " #f;
        PSI4_SKALAXC_FUNCS(PSI4_SKALAXC_RESOLVE)
#undef PSI4_SKALAXC_RESOLVE
        if (!missing.empty()) {
            // can't dlclose: the library may have started threads or loaded libtorch
            tried << "\n    " << candidate << ": lacks SkalaXC C API functions" << missing;
            continue;
        }
        api->version = api->skalaxc_version();
#ifdef PSI4_SKALAXC_HEADER_VERSION
        // SkalaXC is 0.x: a minor version may change the C API, so require the one Psi4 compiled against
        auto major_minor = [](const std::string& v) { return v.substr(0, v.find('.', v.find('.') + 1)); };
        if (major_minor(api->version) != major_minor(PSI4_SKALAXC_HEADER_VERSION)) {
            tried << "\n    " << candidate << ": is SkalaXC " << api->version << ", but Psi4 was built against "
                  << PSI4_SKALAXC_HEADER_VERSION;
            continue;
        }
#endif
        Dl_info info;
        if (dladdr(reinterpret_cast<const void*>(api->skalaxc_version), &info) != 0 && info.dli_fname != nullptr)
            api->path = info.dli_fname;
        else
            api->path = candidate;
        loaded_api = api.release();
        return *loaded_api;
    }
    throw PSIEXCEPTION(
        "SkalaXC: could not load libskalaxc. Set option SKALAXC_LIBRARY (or environment variable "
        "PSI4_SKALAXC_LIBRARY) to its path. Its libtorch must also be loadable. Tried:" +
        tried.str());
}

/// Ds = Da + Db and Dz = Da - Db (RKS: Ds = 2 Da, Dz = 0), in SkalaXC's (GauXC's, CCA) shell ordering.
std::pair<Eigen::MatrixXd, Eigen::MatrixXd> uks_densities(const std::vector<SharedMatrix>& D_AO,
                                                          const BasisSet& primary) {
    Eigen::MatrixXd da = psi::linalg::eigen_map(*D_AO[0]);
    Eigen::MatrixXd ds, dz;
    if (D_AO.size() == 1) {
        ds = 2.0 * da;
        dz = Eigen::MatrixXd::Zero(da.rows(), da.cols());
    } else {
        Eigen::MatrixXd db = psi::linalg::eigen_map(*D_AO[1]);
        ds = da + db;
        dz = da - db;
    }
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary.has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(primary);
        ds = permuter * ds * permuter.transpose();
        dz = permuter * dz * permuter.transpose();
    }
#endif
    return {ds, dz};
}

void zero_density_quadratures(std::map<std::string, double>& quad_values) {
    for (const auto* key : {"RHO_A", "RHO_AX", "RHO_AY", "RHO_AZ", "RHO_B", "RHO_BX", "RHO_BY", "RHO_BZ"})
        quad_values[key] = 0.0;
}

}  // namespace

std::pair<std::string, std::string> skalaxc_load(const std::string& user_path) {
    const auto& api = skalaxc_api(user_path);
    return {api.path, api.version};
}

namespace skalaxc_detail {
/// The SkalaXC objects behind one integrator, destroyed in reverse order of creation.
struct Pipeline {
    const SkalaXCApi& api;
    skalaxc_runtime_environment_t rt = nullptr;
    skalaxc_molecule_t mol = nullptr;
    skalaxc_basisset_t basis = nullptr;
    skalaxc_molgrid_t molgrid = nullptr;
    skalaxc_load_balancer_t lb = nullptr;
    skalaxc_molecular_weights_t mw = nullptr;
    skalaxc_functional_t func = nullptr;
    skalaxc_xc_integrator_t integrator = nullptr;

    explicit Pipeline(const SkalaXCApi& a) : api(a) {}
    ~Pipeline() {
        api.skalaxc_xc_integrator_destroy(integrator);
        api.skalaxc_functional_destroy(func);
        api.skalaxc_molecular_weights_destroy(mw);
        api.skalaxc_load_balancer_destroy(lb);
        api.skalaxc_molgrid_destroy(molgrid);
        api.skalaxc_basisset_destroy(basis);
        api.skalaxc_molecule_destroy(mol);
        api.skalaxc_runtime_environment_destroy(rt);
    }
};
}  // namespace skalaxc_detail

SkalaXCManager::SkalaXCManager(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary,
                               Options& options)
    : DensityFunctionalIntegratorManager(primary, options), functional_(functional) {}

SkalaXCManager::~SkalaXCManager() = default;

void SkalaXCManager::initialize() {
    if (!functional_->is_onedft())
        throw PSIEXCEPTION("SkalaXC evaluates only learned functionals (model files), not " + functional_->name() +
                           ".");

    const auto& api = skalaxc_api(options_.get_str("SKALAXC_LIBRARY"));
    library_path_ = api.path;
    library_version_ = api.version;
    auto p = std::make_unique<skalaxc_detail::Pipeline>(api);

    api.check(api.skalaxc_runtime_environment_create(&p->rt), "runtime environment");

    // Molecule. As for GauXC, a ghost atom enters with its true atomic number: it carries grid points,
    //   and a nonlocal model (e.g., Skala) sees it as an atom.
    auto mol = primary_->molecule();
    const int natom = mol->natom();
    std::vector<int64_t> Z(natom);
    std::vector<double> xyz(3 * natom);
    for (int a = 0; a < natom; ++a) {
        Z[a] = mol->true_atomic_number(a);
        xyz[3 * a] = mol->x(a);
        xyz[3 * a + 1] = mol->y(a);
        xyz[3 * a + 2] = mol->z(a);
    }
    api.check(api.skalaxc_molecule_from_arrays(natom, Z.data(), xyz.data(), &p->mol), "molecule");

    // Basis set, with Psi4's normalized contraction coefficients taken as-is
    api.check(api.skalaxc_basisset_create(&p->basis), "basis set");
    for (int s = 0; s < primary_->nshell(); ++s) {
        const auto& sh = primary_->shell(s);
        const int nprim = sh.nprimitive();
        std::vector<double> exps(nprim), coefs(nprim);
        for (int k = 0; k < nprim; ++k) {
            exps[k] = sh.exp(k);
            coefs[k] = sh.coef(k);
        }
        const double* center = sh.center();
        api.check(api.skalaxc_basisset_add_shell(p->basis, sh.am(), sh.is_pure() ? 1 : 0, center, nprim, exps.data(),
                                                 coefs.data(), 0),
                  "basis shell " + std::to_string(s));
    }
    if (api.skalaxc_basisset_nbf(p->basis) != primary_->nbf())
        throw PSIEXCEPTION("SkalaXC: basis set has " + std::to_string(api.skalaxc_basisset_nbf(p->basis)) +
                           " functions, but Psi4's has " + std::to_string(primary_->nbf()) + ".");

    // Grid: SkalaXC takes only its preset atomic grids, not radial/spherical point counts
    static const std::unordered_map<std::string, int32_t> grid_map = {
        {"FINE", SkalaXC_AtomicGridSizeDefault_FineGrid},
        {"ULTRAFINE", SkalaXC_AtomicGridSizeDefault_UltraFineGrid},
        {"SUPERFINE", SkalaXC_AtomicGridSizeDefault_SuperFineGrid},
        {"GM3", SkalaXC_AtomicGridSizeDefault_GM3},
        {"GM5", SkalaXC_AtomicGridSizeDefault_GM5},
        {"PYSCF0", SkalaXC_AtomicGridSizeDefault_PySCF0},
        {"PYSCF1", SkalaXC_AtomicGridSizeDefault_PySCF1},
        {"PYSCF2", SkalaXC_AtomicGridSizeDefault_PySCF2},
        {"PYSCF3", SkalaXC_AtomicGridSizeDefault_PySCF3},
        {"PYSCF4", SkalaXC_AtomicGridSizeDefault_PySCF4},
        {"PYSCF5", SkalaXC_AtomicGridSizeDefault_PySCF5},
        {"PYSCF6", SkalaXC_AtomicGridSizeDefault_PySCF6},
        {"PYSCF7", SkalaXC_AtomicGridSizeDefault_PySCF7},
        {"PYSCF8", SkalaXC_AtomicGridSizeDefault_PySCF8},
        {"PYSCF9", SkalaXC_AtomicGridSizeDefault_PySCF9},
    };
    static const std::unordered_map<std::string, int32_t> radial_map = {
        {"MURA", SkalaXC_RadialQuad_MuraKnowles},
        {"TREUTLER", SkalaXC_RadialQuad_TreutlerAhlrichs},
        {"EM", SkalaXC_RadialQuad_MurrayHandyLaming},
        {"BECKE", SkalaXC_RadialQuad_Becke},
    };
    static const std::unordered_map<std::string, int32_t> pruning_map = {
        {"NONE", SkalaXC_PruningScheme_Unpruned},
        {"ROBUST", SkalaXC_PruningScheme_Robust},
        {"TREUTLER", SkalaXC_PruningScheme_Treutler},
    };
    static const std::unordered_map<std::string, int32_t> nuclear_map = {
        {"STRATMANN", SkalaXC_XCWeightAlg_SSF},
        {"BECKE", SkalaXC_XCWeightAlg_Becke},
    };
    skalaxc_grid_settings_t grid;
    api.skalaxc_grid_settings_default(&grid);
    grid.atomic_grid = grid_map.at(options_.get_str("SKALAXC_GRID"));
    grid.radial_quad = radial_map.at(options_.get_str("SKALAXC_RADIAL_SCHEME"));
    grid.pruning = pruning_map.at(options_.get_str("SKALAXC_PRUNING_SCHEME"));
    grid.batch_size = options_.get_int("SKALAXC_GRID_BATCH_SIZE");
    api.check(api.skalaxc_molgrid_create_default(p->mol, &grid, &p->molgrid), "molecular grid");

    api.check(api.skalaxc_load_balancer_create(SkalaXC_ExecutionSpace_Host, p->rt, p->mol, p->molgrid, p->basis,
                                               &p->lb),
              "load balancer");
    api.check(api.skalaxc_molecular_weights_create(SkalaXC_ExecutionSpace_Host,
                                                   nuclear_map.at(options_.get_str("SKALAXC_NUCLEAR_SCHEME")), &p->mw),
              "molecular weights");
    api.check(api.skalaxc_molecular_weights_modify_weights(p->mw, p->lb), "partitioning weights");

    // Model: SKALAXC_MODEL_DIR first, else as SkalaXC resolves it (its aliases PBE/TPSS/LDA, a path,
    //   or a file in its model directory or in environment variable SKALAXC_MODEL_PATH)
    model_ = functional_->onedft_model();
    const std::string user_dir = options_.get_str("SKALAXC_MODEL_DIR");
    if (!user_dir.empty()) {
        auto candidate = fs::path(user_dir) / model_;
        if (!fs::is_regular_file(candidate))
            throw PSIEXCEPTION("SkalaXC: model file '" + model_ + "' for learned functional " + functional_->name() +
                               " not found in SKALAXC_MODEL_DIR (" + user_dir + ").");
        model_ = candidate.string();
    }
    api.check(api.skalaxc_functional_create(model_.c_str(), &p->func),
              "loading model '" + model_ + "' for " + functional_->name());
    api.check(api.skalaxc_xc_integrator_create(SkalaXC_ExecutionSpace_Host, p->func, p->lb, &p->integrator),
              "integrator");

    pipeline_ = std::move(p);
}

void SkalaXCManager::print_header() const {
    outfile->Printf("  ===> DFT Potential <===\n\n");
    functional_->print("outfile", options_.get_int("PRINT"));
    outfile->Printf("   => SkalaXC Quadrature <=\n\n");
    outfile->Printf("    SkalaXC Library        = %s (v%s)\n", library_path_.c_str(), library_version_.c_str());
    outfile->Printf("    Model                  = %s\n", model_.c_str());
    outfile->Printf("    Execution Space        = %14s\n", "Host (CPU)");
    outfile->Printf("    Atomic Grid            = %14s\n", options_.get_str("SKALAXC_GRID").c_str());
    outfile->Printf("    Radial Scheme          = %14s\n", options_.get_str("SKALAXC_RADIAL_SCHEME").c_str());
    outfile->Printf("    Pruning Scheme         = %14s\n", options_.get_str("SKALAXC_PRUNING_SCHEME").c_str());
    outfile->Printf("    Nuclear Scheme         = %14s\n", options_.get_str("SKALAXC_NUCLEAR_SCHEME").c_str());
    outfile->Printf("    Grid Batch Size        = %14d\n", options_.get_int("SKALAXC_GRID_BATCH_SIZE"));
    outfile->Printf("\n\n");
}

std::map<std::string, double> SkalaXCManager::compute_V(std::vector<SharedMatrix> ret) {
    timer_on(get_timer_name() + ": Form V");
    const auto& api = pipeline_->api;
    auto [ds, dz] = uks_densities(D_AO_, *primary_);
    Eigen::MatrixXd vs(ds.rows(), ds.cols()), vz(ds.rows(), ds.cols());
    double e_xc = 0.0;
    api.check(api.skalaxc_xc_integrator_eval_exc_vxc_uks(pipeline_->integrator, ds.data(), dz.data(), vs.data(),
                                                         vz.data(), &e_xc),
              "EXC/VXC");
    Eigen::MatrixXd v_a = vs + vz;
    Eigen::MatrixXd v_b = vs - vz;
#if psi4_SHGSHELL_ORDERING != LIBINT_SHGSHELL_ORDERING_STANDARD
    if (primary_->has_puream()) {
        auto permuter = linalg::generate_permutation_to_cca(*primary_);
        v_a = permuter.transpose() * v_a * permuter;
        v_b = permuter.transpose() * v_b * permuter;
    }
#endif

    // RKS takes only the alpha potential, which equals the beta one for Dz = 0
    auto ao_a = psi::linalg::matrix_from_eigen(v_a);
    auto ao_b = psi::linalg::matrix_from_eigen(v_b);
    const Matrix* ao[2] = {&ao_a, &ao_b};
    for (size_t i = 0; i < ret.size(); i++) {
        if (AO2USO_) {
            ret[i]->apply_symmetry(*ao[i], *AO2USO_);
        } else {
            ret[i]->copy(*ao[i]);
        }
    }

    quad_values_["VV10"] = 0.0;
    quad_values_["FUNCTIONAL"] = e_xc;
    zero_density_quadratures(quad_values_);
    timer_off(get_timer_name() + ": Form V");
    return quad_values_;
}

SharedMatrix SkalaXCManager::compute_gradient() {
    timer_on(get_timer_name() + ": Form gradient");
    const auto& api = pipeline_->api;
    auto [ds, dz] = uks_densities(D_AO_, *primary_);
    const int natom = primary_->molecule()->natom();
    auto G = std::make_shared<Matrix>("XC Gradient", natom, 3);
    api.check(api.skalaxc_xc_integrator_eval_exc_grad_uks(pipeline_->integrator, ds.data(), dz.data(),
                                                          G->pointer()[0]),
              "EXC gradient");

    quad_values_["FUNCTIONAL"] = 0.0;
    zero_density_quadratures(quad_values_);
    timer_off(get_timer_name() + ": Form gradient");
    return G;
}

}  // namespace psi

#endif
