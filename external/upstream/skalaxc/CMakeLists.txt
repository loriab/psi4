if(${ENABLE_slakaxc})
    if(NOT "${slakaxc_DIR}" STREQUAL "")
        # a SkalaXC built standalone installs its ExchCXX/IntegratorXX alongside; default to those
        #   (find_package ignores a <Pkg>_DIR holding no config, so a wrong guess just searches)
        if("${IntegratorXX_DIR}" STREQUAL "")
            set(IntegratorXX_DIR ${slakaxc_DIR}/../IntegratorXX)
        endif()
        if("${ExchCXX_DIR}" STREQUAL "")
            set(ExchCXX_DIR ${slakaxc_DIR}/../ExchCXX)
        endif()
    endif()

    get_property(BLAS_LIBRARIES TARGET lapk PROPERTY INTERFACE_LINK_LIBRARIES)

    find_package(slakaxc 1.2 CONFIG)  # edit in codedeps

    if(${slakaxc_FOUND})
        #== SkalaXC variant (cpu|gpu) must be the one slakaxc_ENABLE_GPU asks for ==#
        get_property(_gpu TARGET slakaxc::slakaxc PROPERTY SKALAXC_HAS_DEVICE)

        # SkalaXC v1.1 exports SKALAXC_HAS_DEVICE as TRUE or FALSE; its config version still reads 1.0.0, so check this instead
        if("${_gpu}" STREQUAL "")
            message(FATAL_ERROR "The SkalaXC at ${slakaxc_DIR} predates v1.1 (its slakaxc::slakaxc target lacks SKALAXC_HAS_DEVICE). "
                                "Psi4 requires SkalaXC v1.1 or newer.")
        elseif(slakaxc_ENABLE_GPU AND NOT _gpu)
            message(FATAL_ERROR "slakaxc_ENABLE_GPU=ON, but the SkalaXC at ${slakaxc_DIR} is built without GPU support. "
                                "Point slakaxc_DIR at a GPU-enabled SkalaXC, or set slakaxc_ENABLE_GPU=OFF.")
        elseif(NOT slakaxc_ENABLE_GPU AND _gpu)
            message(FATAL_ERROR "slakaxc_ENABLE_GPU=OFF, but the SkalaXC at ${slakaxc_DIR} is built with GPU support. "
                                "Set slakaxc_ENABLE_GPU=ON (plus CUDA hints like CUDAToolkit_ROOT as needed), or point slakaxc_DIR at a CPU-only SkalaXC.")
        endif()

        #== SkalaXC OneDFT support must be what slakaxc_ENABLE_ONEDFT asks for ==#
        # SkalaXC exports SKALAXC_HAS_ONEDFT only from versions that know OneDFT; absent means FALSE
        get_property(_onedft TARGET slakaxc::slakaxc PROPERTY SKALAXC_HAS_ONEDFT)
        if(slakaxc_ENABLE_ONEDFT AND NOT _onedft)
            message(FATAL_ERROR "slakaxc_ENABLE_ONEDFT=ON, but the SkalaXC at ${slakaxc_DIR} is built without OneDFT support. "
                                "Point slakaxc_DIR at a OneDFT-enabled SkalaXC, or set slakaxc_ENABLE_ONEDFT=OFF.")
        elseif(NOT slakaxc_ENABLE_ONEDFT AND _onedft)
            message(FATAL_ERROR "slakaxc_ENABLE_ONEDFT=OFF, but the SkalaXC at ${slakaxc_DIR} is built with OneDFT support. "
                                "Set slakaxc_ENABLE_ONEDFT=ON (plus Torch hints like Torch_DIR as needed), or point slakaxc_DIR at a SkalaXC without OneDFT.")
        endif()

        #== check if MAGMA-enabled SkalaXC is found, if MAGMA is specified ==#
        get_property(_magma TARGET slakaxc::slakaxc PROPERTY SKALAXC_HAS_MAGMA)
        
        if(${slakaxc_ENABLE_MAGMA} AND (NOT ${slakaxc_ENABLE_GPU}))
           message(FATAL_ERROR "slakaxc_ENABLE_MAGMA turned on, but slakaxc_ENABLE_GPU is turned off! Magma only works with device-enabled SkalaXC instances.")
        endif()
        
        if(${slakaxc_ENABLE_MAGMA} AND (NOT ${_magma}))
           message(FATAL_ERROR "slakaxc_ENABLE_MAGMA turned on, but selected SkalaXC install is not built for Magma support!")
        elseif((NOT ${slakaxc_ENABLE_MAGMA}) AND ${_magma})
           message(WARNING "slakaxc_ENABLE_MAGMA turned off, but selected SkalaXC install is built for Magma support! If you want Magma support for the Psi4/SkalaXC interface, make sure to explicitly turn on slakaxc_ENABLE_MAGMA!")
        endif()

        #== normal print-out and library addition ==#
        get_property(_loc TARGET slakaxc::slakaxc PROPERTY LOCATION)
        message(STATUS "${Cyan}Found slakaxc ${ColourReset}: ${_loc} (found version ${slakaxc_VERSION})")
        add_library(slakaxc_external INTERFACE)  # dummy

        if(${CMAKE_INSIST_FIND_PACKAGE_slakaxc})
            message(VERBOSE "Suitable slakaxc located externally as user insists")
        endif()

    else()
        if(${CMAKE_INSIST_FIND_PACKAGE_slakaxc})
            message(FATAL_ERROR "Suitable slakaxc could not be externally located as user insists. ${slakaxc_NOT_FOUND_MESSAGE}\n"
                                "A GPU-enabled SkalaXC also needs its CUDA dependencies found: set slakaxc_ENABLE_GPU=ON and, as needed, CUDAToolkit_ROOT.")
        endif()

        set(CMAKE_CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}" CACHE STRING "CUDA architectures")

        if(${slakaxc_ENABLE_GPU} AND (NOT DEFINED CMAKE_CUDA_ARCHITECTURES OR "${CMAKE_CUDA_ARCHITECTURES}" STREQUAL ""))
           message(FATAL_ERROR "Internal GPU-enabled SkalaXC construction specified, but CMAKE_CUDA_ARCHITECTURES is not defined!")
        endif()

        message(STATUS "Suitable slakaxc could not be located, ${Magenta}Building slakaxc${ColourReset} instead.")

        include(ExternalProject)
        ExternalProject_Add(slakaxc_external
            DEPENDS lapack_external 
                    libxc_external
                    gau2grid_external
            URL https://github.com/microsoft/skala/archive/0ac9a53.tar.gz  # edit in codedeps
            UPDATE_COMMAND ""
            CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=${STAGED_INSTALL_PREFIX}
                   -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
                   -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
                   -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                   # SkalaXC sets no C++ standard itself; libtorch headers (OneDFT/Skala) require C++20
                   -DCMAKE_CXX_STANDARD=${psi4_CXX_STANDARD}
                   -DCMAKE_INSTALL_LIBDIR=${CMAKE_INSTALL_LIBDIR}
                   -DCMAKE_INSTALL_INCLUDEDIR=${CMAKE_INSTALL_INCLUDEDIR}
                   -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}
                   -DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}
                   -DSKALAXC_ENABLE_CUDA=${slakaxc_ENABLE_GPU}
                   -DLibxc_DIR=${Libxc_DIR}
                   -Dgau2grid_DIR=${gau2grid_DIR}
                   -DCMAKE_POSITION_INDEPENDENT_CODE=${BUILD_FPIC}
                   -DBUILD_SHARED_LIBS=${BUILD_SHARED_LIBS}
                   -DOpenMP_C_FLAGS:STRING=${OpenMP_C_FLAGS}
                   -DOpenMP_CXX_FLAGS:STRING=${OpenMP_CXX_FLAGS}
                   -DOpenMP_omp_LIBRARY=${OpenMP_omp_LIBRARY}
                   -DOpenMP_gomp_LIBRARY=${OpenMP_gomp_LIBRARY}
                   -DOpenMP_iomp5_LIBRARY=${OpenMP_iomp5_LIBRARY}
                   -DOpenMP_pthread_LIBRARY=${OpenMP_pthread_LIBRARY}
                   -DSKALAXC_ENABLE_MPI=OFF
                   -DSKALAXC_ENABLE_TESTS=OFF
                   -DSKALAXC_ENABLE_HDF5=OFF
                   -DSKALAXC_ENABLE_MAGMA=${slakaxc_ENABLE_MAGMA}
                   -DSKALAXC_ENABLE_ONEDFT=${slakaxc_ENABLE_ONEDFT}
                   -DCMAKE_POLICY_VERSION_MINIMUM=3.5
            CMAKE_CACHE_ARGS -DCMAKE_C_FLAGS:STRING=${CMAKE_C_FLAGS}
                         -DCMAKE_CXX_FLAGS:STRING=${CMAKE_CXX_FLAGS}
                         -DCMAKE_C_COMPILER_ARG1:STRING=${CMAKE_C_COMPILER_ARG1}
                         -DCMAKE_CXX_COMPILER_ARG1:STRING=${CMAKE_CXX_COMPILER_ARG1}
                         -DOpenMP_C_LIB_NAMES:STRING=${OpenMP_C_LIB_NAMES}
                         -DOpenMP_CXX_LIB_NAMES:STRING=${OpenMP_CXX_LIB_NAMES}
                         -DBLAS_LIBRARIES:STRING=${BLAS_LIBRARIES}
                         -DCMAKE_CUDA_ARCHITECTURES:STRING=${CMAKE_CUDA_ARCHITECTURES}
                         # CMAKE_PREFIX_PATH propagates to SkalaXC's FetchContent builds (ExchCXX)
                         # allowing ExchCXX to find Psi4's LibXC without rebuilding from source
                         -DCMAKE_PREFIX_PATH:STRING=${STAGED_INSTALL_PREFIX};${CMAKE_PREFIX_PATH})
        set(slakaxc_DIR ${STAGED_INSTALL_PREFIX}/lib/cmake/slakaxc CACHE PATH "path to internally built slakaxcConfig.cmake" FORCE)
        # SkalaXC's FetchContent builds of its dependencies stage alongside it
        set(ExchCXX_DIR ${STAGED_INSTALL_PREFIX}/lib/cmake/ExchCXX CACHE PATH "path to internally built ExchCXXConfig.cmake" FORCE)
        if("${IntegratorXX_DIR}" STREQUAL "")
            set(IntegratorXX_DIR ${STAGED_INSTALL_PREFIX}/lib/cmake/IntegratorXX CACHE PATH "path to internally built IntegratorXXConfig.cmake" FORCE)
        endif()
    endif()
else()
    message(STATUS "Optional addon ${Blue}unsought: slakaxc${ColourReset}")
    add_library(slakaxc_external INTERFACE)  # dummy
endif()
