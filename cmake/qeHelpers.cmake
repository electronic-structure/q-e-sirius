###########################################################
# QE build helper functions
###########################################################

if(NOT TARGET QEGlobalCompileDefinitions)
    add_library(QEGlobalCompileDefinitions INTERFACE)
endif()

function(qe_add_global_compile_definitions DEF)
    if(TARGET QEGlobalCompileDefinitions)
        set_property(TARGET QEGlobalCompileDefinitions APPEND
                     PROPERTY INTERFACE_COMPILE_DEFINITIONS ${DEF} ${ARGN})
    endif()
endfunction(qe_add_global_compile_definitions)

function(qe_get_global_compile_definitions OUTVAR)
    if(TARGET QEGlobalCompileDefinitions)
        get_target_property(defs QEGlobalCompileDefinitions
            INTERFACE_COMPILE_DEFINITIONS)
        set(${OUTVAR} ${defs} PARENT_SCOPE)
    endif()
endfunction(qe_get_global_compile_definitions)

function(qe_get_fortran_cpp_flag OUTVAR)
    if(DEFINED Fortran_PREPROCESSOR_FLAGS)
        set(${OUTVAR} "${Fortran_PREPROCESSOR_FLAGS}" PARENT_SCOPE)
    else()
        # TODO actual flag check
	if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel") 
	  set (${OUTVAR} "-fpp;-allow;nofpp_comments" PARENT_SCOPE)
        else() 
          set(${OUTVAR} "-cpp" PARENT_SCOPE)
        endif() 
    endif()
endfunction(qe_get_fortran_cpp_flag)

function(qe_preprocess_source IN OUT)
    qe_get_global_compile_definitions(global_defs)
    foreach(DEF ${global_defs})
        list(APPEND global_flags "-D${DEF}")
    endforeach()
    get_filename_component(out_dir ${OUT} DIRECTORY)
    if(NOT EXISTS ${out_dir})
        file(MAKE_DIRECTORY ${out_dir})
    endif()
    add_custom_command(
        OUTPUT ${OUT}
        COMMAND ${QE_CPP_FULL_PATH} -P ${global_flags} -E ${IN} > ${OUT}
        MAIN_DEPENDENCY ${IN}
        COMMENT "Preprocessing ${IN}"
        VERBATIM)    
endfunction(qe_preprocess_source)

function(qe_fix_fortran_modules TGT)
    set(targets ${TGT} ${ARGN})
    foreach(tgt IN LISTS targets)
        get_target_property(tgt_type ${tgt} TYPE)
        # Interface libraries compile no sources, so module-related
        # properties do not apply to them.
        if(NOT ${tgt_type} STREQUAL "INTERFACE_LIBRARY")
            # set module path to tgt_binary_dir/mod
            get_target_property(tgt_binary_dir ${tgt} BINARY_DIR)
            set_target_properties(${tgt}
                PROPERTIES
                    Fortran_MODULE_DIRECTORY ${tgt_binary_dir}/mod/${TGT})
            # make module directory available for clients of TGT 
            target_include_directories(${tgt}
                PUBLIC
                    $<BUILD_INTERFACE:$<$<COMPILE_LANGUAGE:Fortran>:${tgt_binary_dir}/mod/${TGT}>>
                INTERFACE
                    $<INSTALL_INTERFACE:$<$<COMPILE_LANGUAGE:Fortran>:${QE_INSTALL_Fortran_MODULES}/qe/${TGT}>>)
        endif()
    endforeach()
endfunction(qe_fix_fortran_modules)

function(qe_enable_cuda_fortran SRCS)
    if(QE_ENABLE_CUDA)
        foreach(src IN LISTS SRCS)
            set_source_files_properties(${src} 
                PROPERTIES
                    COMPILE_OPTIONS "${QE_CUDA_COMPILE_OPTIONS}")
        endforeach()
    endif()
endfunction(qe_enable_cuda_fortran)

function(_qe_add_cuda_link_flags TGT)
    if(CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC")
        get_target_property(target_type ${TGT} TYPE)
        if(target_type STREQUAL "EXECUTABLE")
            target_link_options(${TGT}
                PRIVATE
                    ${QE_CUDA_COMPILE_OPTIONS})
        endif()
    endif()
endfunction(_qe_add_cuda_link_flags)

function(qe_git_submodule_update PATH)
    get_filename_component(SUBMODULE_NAME ${PATH} NAME)
    get_filename_component(SUBMODULE_UPPER_DIR ${PATH} DIRECTORY)
    set(commit_hash_file "${qe_SOURCE_DIR}/${SUBMODULE_UPPER_DIR}/submodule_commit_hash_records")
    set(submodule_dir "${qe_SOURCE_DIR}/${PATH}")

    # Extract recorded commit hash from submodule_commit_hash_records (no external grep needed)
    set(RECORD_HASH "")
    if(EXISTS "${commit_hash_file}")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${commit_hash_file}")
        file(STRINGS "${commit_hash_file}" _record_lines REGEX "^[0-9a-f]+[ \t]+${SUBMODULE_NAME}$")
        if(_record_lines)
            list(GET _record_lines 0 _record_line)
            string(REGEX REPLACE "[ \t]+" ";" _record_tokens "${_record_line}")
            list(GET _record_tokens 0 RECORD_HASH)
        endif()
    endif()

    # Validate submodule_commit_hash_records against git database when in a git checkout
    if(IS_GIT_PROJECT AND Git_FOUND AND EXISTS "${commit_hash_file}")
        execute_process(COMMAND ${GIT_EXECUTABLE} ls-tree HEAD ${PATH}
                        OUTPUT_VARIABLE DATABASE_STRING
                        WORKING_DIRECTORY ${qe_SOURCE_DIR}
                        OUTPUT_STRIP_TRAILING_WHITESPACE)
        string(REGEX REPLACE "[ \t]+" ";" DATABASE_OUTPUT "${DATABASE_STRING}")
        list(LENGTH DATABASE_OUTPUT _db_len)
        if(_db_len GREATER 2)
            list(GET DATABASE_OUTPUT 2 DATABASE_HASH)
            if(NOT DATABASE_HASH STREQUAL RECORD_HASH)
                message(FATAL_ERROR "If you are a user, please file a bug report! "
                                    "If you are a developer, probably submodule '${SUBMODULE_NAME}' is being touched. "
                                    "Inconsistent submodule commit hashes have been detected.\n"
                                    "  ${DATABASE_HASH} from repo data base.\n"
                                    "  ${RECORD_HASH} from 'submodule_commit_hash_records' file.\n")
            endif()
        endif()
    endif()

    # Check if the submodule directory already contains source files (works for bundled tarballs without .git)
    file(GLOB _submodule_entries "${submodule_dir}/*")
    if(_submodule_entries)
        if(NOT EXISTS "${submodule_dir}/.git")
            message(STATUS "Found populated external directory ${submodule_dir}; skipping submodule fetch.")
            return()
        endif()
        if(NOT QE_AUTO_SUBMODULE_UPDATE OR NOT Git_FOUND)
            return()
        endif()
        if(RECORD_HASH)
            execute_process(COMMAND ${GIT_EXECUTABLE} -C "${submodule_dir}" rev-parse HEAD
                            OUTPUT_VARIABLE CURRENT_HASH
                            OUTPUT_STRIP_TRAILING_WHITESPACE
                            ERROR_QUIET)
            if(CURRENT_HASH STREQUAL RECORD_HASH)
                return()
            endif()
        endif()
    endif()

    if(NOT QE_AUTO_SUBMODULE_UPDATE)
        message(FATAL_ERROR
            "External component '${SUBMODULE_NAME}' is not populated at '${submodule_dir}' "
            "and QE_AUTO_SUBMODULE_UPDATE=OFF.\n"
            "Pre-populate it via 'external/initialize_external_repos.sh ${SUBMODULE_NAME}', "
            "unpack its sources into '${submodule_dir}', or use an external installation "
            "(-DQE_<PKG>_INTERNAL=OFF).")
    endif()

    set(_init_script "${qe_SOURCE_DIR}/${SUBMODULE_UPPER_DIR}/initialize_external_repos.sh")
    if(NOT EXISTS "${_init_script}")
        message(FATAL_ERROR "Failed to find '${_init_script}' to initialize '${SUBMODULE_NAME}'!")
    endif()

    find_program(_qe_sh_exe sh)
    if(NOT _qe_sh_exe)
        message(FATAL_ERROR "A POSIX shell (sh) is required to run '${_init_script}' for '${SUBMODULE_NAME}'.")
    endif()

    execute_process(COMMAND ${_qe_sh_exe} "${_init_script}" "${SUBMODULE_NAME}"
                    WORKING_DIRECTORY "${qe_SOURCE_DIR}"
                    RESULT_VARIABLE _submod_rc)
    if(_submod_rc)
        message(FATAL_ERROR "Failed to initialize external component '${SUBMODULE_NAME}' (exit code ${_submod_rc}).")
    endif()
endfunction(qe_git_submodule_update)

function(qe_add_executable EXE)
    add_executable(${EXE} ${ARGN})
    _qe_add_target(${EXE} ${ARGN})
endfunction(qe_add_executable)

function(qe_add_library LIB)
    add_library(${LIB} ${ARGN})
    set_target_properties(${LIB} PROPERTIES
        SOVERSION ${PROJECT_VERSION_MAJOR}
        VERSION ${PROJECT_VERSION}
    )
    _qe_add_target(${LIB} ${ARGN})
endfunction(qe_add_library)

# Only use this one for Fortran targets
function(_qe_add_target TGT)
    if(TARGET QEGlobalCompileDefinitions)
        target_link_libraries(${TGT} PUBLIC QEGlobalCompileDefinitions)
    endif()
    qe_fix_fortran_modules(${TGT})
    qe_get_fortran_cpp_flag(f_cpp_flag)
    target_compile_options(${TGT} PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:${f_cpp_flag}>)
    if(QE_ENABLE_CUDA)
        _qe_add_cuda_link_flags(${TGT})
    endif()
endfunction(_qe_add_target)

function(qe_install_targets TGT)
    set(targets ${TGT} ${ARGN})
    install(TARGETS ${targets}
        EXPORT qeTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} # Windows needs RUNTIME also for libraries
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/qe/${TGT})
    foreach(tgt IN LISTS targets)
        get_target_property(tgt_type ${tgt} TYPE)
        if(NOT ${tgt_type} STREQUAL "EXECUTABLE")
            # If the target generates Fortran modules, make sure
            # to install them as well to a proper location
            get_target_property(tgt_module_dir ${tgt} Fortran_MODULE_DIRECTORY)
            if(tgt_module_dir)
                install(DIRECTORY ${tgt_module_dir}/
                    DESTINATION ${QE_INSTALL_Fortran_MODULES}/qe/${TGT})
            endif()
        endif()
    endforeach()
endfunction(qe_install_targets)

function(qe_ensure_build_type DEFAULT)
    if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
        message(STATUS "Setting build type to '${DEFAULT}' as none was specified")
        set(CMAKE_BUILD_TYPE "${DEFAULT}"
            CACHE STRING "Choose the type of build." FORCE)
        # Set the possible values of build type for cmake-gui
        set_property(CACHE CMAKE_BUILD_TYPE
            PROPERTY
                STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
    endif()
endfunction(qe_ensure_build_type)

if(TARGET QEGlobalCompileDefinitions)
    qe_install_targets(QEGlobalCompileDefinitions)
endif()
