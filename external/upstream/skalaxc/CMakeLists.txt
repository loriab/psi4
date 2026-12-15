if(${ENABLE_skalaxc})
    # SkalaXC (https://github.com/microsoft/skala, SkalaXC/ subdirectory) embeds its own GauXC, ExchCXX, and
    #   IntegratorXX with hidden symbols, so it is independent of any GauXC Psi4 also uses. Psi4 compiles against
    #   its C headers only and dlopens libskalaxc at runtime, so locating it here needs no LibTorch; building it does.
    find_package(SkalaXC 0.1 CONFIG COMPONENTS CXX)  # edit in codedeps

    if(${SkalaXC_FOUND})
        get_property(_loc TARGET SkalaXC::skalaxc PROPERTY LOCATION)
        message(STATUS "${Cyan}Found SkalaXC${ColourReset}: ${_loc} (found version ${SkalaXC_VERSION})")
        add_library(skalaxc_external INTERFACE)  # dummy

        if(${CMAKE_INSIST_FIND_PACKAGE_SkalaXC})
            message(VERBOSE "Suitable SkalaXC located externally as user insists")
        endif()

    else()
        if(${CMAKE_INSIST_FIND_PACKAGE_SkalaXC})
            message(FATAL_ERROR "Suitable SkalaXC could not be externally located as user insists. ${SkalaXC_NOT_FOUND_MESSAGE}")
        endif()

        message(STATUS "Suitable SkalaXC could not be located, ${Magenta}Building SkalaXC${ColourReset} instead. "
                       "This needs LibTorch (findable through CMAKE_PREFIX_PATH), Eigen >=5, and a C++20 standard library with <format>.")

        get_property(BLAS_LIBRARIES TARGET lapk PROPERTY INTERFACE_LINK_LIBRARIES)

        set(_skalaxc_model_args)
        foreach(_var SKALAXC_MODEL_PATH SKALAXC_DOWNLOAD_MODELS)
            if(DEFINED ${_var})
                list(APPEND _skalaxc_model_args -D${_var}:STRING=${${_var}})
            endif()
        endforeach()

        include(ExternalProject)
        ExternalProject_Add(skalaxc_external
            DEPENDS lapack_external
            URL https://github.com/microsoft/skala/archive/0ac9a53.tar.gz  # edit in codedeps
            SOURCE_SUBDIR SkalaXC
            UPDATE_COMMAND ""
            CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=${STAGED_INSTALL_PREFIX}
                       -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
                       -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
                       -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                       -DCMAKE_INSTALL_LIBDIR=${CMAKE_INSTALL_LIBDIR}
                       -DCMAKE_INSTALL_INCLUDEDIR=${CMAKE_INSTALL_INCLUDEDIR}
                       -DCMAKE_INSTALL_DATADIR=${CMAKE_INSTALL_DATADIR}
                       -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}
                       -DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}
                       -DOpenMP_C_FLAGS:STRING=${OpenMP_C_FLAGS}
                       -DOpenMP_CXX_FLAGS:STRING=${OpenMP_CXX_FLAGS}
                       -DOpenMP_omp_LIBRARY=${OpenMP_omp_LIBRARY}
                       -DOpenMP_gomp_LIBRARY=${OpenMP_gomp_LIBRARY}
                       -DOpenMP_iomp5_LIBRARY=${OpenMP_iomp5_LIBRARY}
                       -DOpenMP_pthread_LIBRARY=${OpenMP_pthread_LIBRARY}
                       # Psi4 drives SkalaXC on the host, serially, through the C API
                       -DSKALAXC_ENABLE_CUDA=OFF
                       -DSKALAXC_ENABLE_MPI=OFF
                       -DSKALAXC_ENABLE_HDF5=OFF
                       -DSKALAXC_BUILD_FORTRAN=OFF
                       -DSKALAXC_BUILD_TESTS=OFF
                       -DSKALAXC_BUILD_EXAMPLES=OFF
            CMAKE_CACHE_ARGS -DCMAKE_C_FLAGS:STRING=${CMAKE_C_FLAGS}
                             -DCMAKE_CXX_FLAGS:STRING=${CMAKE_CXX_FLAGS}
                             -DCMAKE_C_COMPILER_ARG1:STRING=${CMAKE_C_COMPILER_ARG1}
                             -DCMAKE_CXX_COMPILER_ARG1:STRING=${CMAKE_CXX_COMPILER_ARG1}
                             -DOpenMP_C_LIB_NAMES:STRING=${OpenMP_C_LIB_NAMES}
                             -DOpenMP_CXX_LIB_NAMES:STRING=${OpenMP_CXX_LIB_NAMES}
                             -DBLAS_LIBRARIES:STRING=${BLAS_LIBRARIES}
                             # LibTorch, Eigen, nlohmann_json are found through CMAKE_PREFIX_PATH
                             -DCMAKE_PREFIX_PATH:STRING=${STAGED_INSTALL_PREFIX};${CMAKE_PREFIX_PATH}
                             # Baseline models (pbe.fun, ...) are hash-checked downloads. For an offline build,
                             #   pre-seed a directory and pass -DSKALAXC_MODEL_PATH=<dir> -DSKALAXC_DOWNLOAD_MODELS=OFF
                             ${_skalaxc_model_args})
        set(SkalaXC_DIR ${STAGED_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/cmake/SkalaXC CACHE PATH "path to internally built SkalaXCConfig.cmake" FORCE)
    endif()
else()
    message(STATUS "Optional addon ${Blue}unsought: SkalaXC${ColourReset}")
    add_library(skalaxc_external INTERFACE)  # dummy
endif()
