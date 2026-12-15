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

#ifndef LIBFOCK_SKALAXC_INT_H
#define LIBFOCK_SKALAXC_INT_H
#ifdef USING_skalaxc

#include "integrator_manager.h"

#include <memory>
#include <string>

namespace psi {

class SuperFunctional;

namespace skalaxc_detail {
struct Pipeline;
}

/// Learned (TorchScript-model) functionals through SkalaXC (https://github.com/microsoft/skala).
///
/// Psi4 compiles against SkalaXC's C headers only. libskalaxc (and through it libtorch) is
/// dlopen'd on first use, so a Psi4 built with ENABLE_skalaxc runs without either present; if
/// the library can't be loaded, initialize() throws and the dispatcher drops this manager.
/// SkalaXC is UKS-only, so RKS enters as Ds = 2 Da, Dz = 0. No fxc, so no TDDFT or Hessians.
class SkalaXCManager : public DensityFunctionalIntegratorManager {
   protected:
    std::shared_ptr<SuperFunctional> functional_;
    std::unique_ptr<skalaxc_detail::Pipeline> pipeline_;
    std::string library_path_;
    std::string library_version_;
    std::string model_;

   public:
    SkalaXCManager(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary,
                   Options& options);
    ~SkalaXCManager();
    std::shared_ptr<SuperFunctional> functional() const override { return functional_; }
    void initialize() override;
    void print_header() const override;
    std::string get_name() const override { return "SkalaXC"; }
    std::string get_timer_name() const override { return "SkalaXC"; }

    std::map<std::string, double> compute_V(std::vector<SharedMatrix> ret) override;
    bool can_compute_gradient() override { return true; }
    SharedMatrix compute_gradient() override;
};

/// Path and version of the libskalaxc that SKALAXC would use, loading it if not yet loaded.
/// Throws, with the reason, if none can be loaded.
std::pair<std::string, std::string> skalaxc_load(const std::string& user_path = "");

}  // namespace psi

#endif
#endif
