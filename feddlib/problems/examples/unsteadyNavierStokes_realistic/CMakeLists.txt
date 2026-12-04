tribits_add_executable(
	unsteadyNavierStokes_realistic
	SOURCES main.cpp
)

set(realistic_example_inputs
	parametersProblem.xml parametersPrec.xml parametersSolver.xml
	parametersPrecLaplace.xml parametersSolverLaplace.xml
	simulation_metadata.txt fluid.mesh README.md)
tribits_copy_files_to_binary_dir(data_unsteadyNavierStokes_realistic
	SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}
	SOURCE_FILES ${realistic_example_inputs}
	DEST_DIR ${CMAKE_CURRENT_BINARY_DIR}
	DEST_FILES ${realistic_example_inputs}
	EXEDEPS unsteadyNavierStokes_realistic
)
