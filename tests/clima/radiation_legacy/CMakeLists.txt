# Original two-stream solver, isolated so it never enters the library or wheel.
add_library(clima_legacy STATIC
  clima_radtran_types.f90
  clima_radtran_types_create.f90
  clima_radtran_twostream.f90
  clima_radtran_radiate.f90
  clima_radtran.f90)
set_target_properties(clima_legacy PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_include_directories(clima_legacy PUBLIC "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_link_libraries(clima_legacy PUBLIC clima)

target_sources(clima_test_radtran PRIVATE test_radtran_equivalence.f90)
target_link_libraries(clima_test_radtran clima_legacy)
