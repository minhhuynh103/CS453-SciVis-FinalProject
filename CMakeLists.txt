cmake_minimum_required(VERSION 3.13...3.31)

project(SciVis)

set(SRC learnply)
set(SOURCES 
    ${SRC}/learnply.cpp
    ${SRC}/ply.cpp
    ${SRC}/polyhedron.cpp
    ${SRC}/ibfv.cpp
    ${SRC}/tmatrix.cpp
    ${SRC}/trackball.cpp
    ${SRC}/drawUtil.cpp
    ${SRC}/project1.cpp
    ${SRC}/project2.cpp
    ${SRC}/project3.cpp
    ${SRC}/outline.cpp
    ${SRC}/trace_view.cpp
    ${SRC}/ellipse_fit.cpp
    ${SRC}/virion_set.cpp
    ${SRC}/shape_model.cpp
    ${SRC}/inflate.cpp
    ${SRC}/spikes.cpp
)
set(HEADERS
    ${SRC}/ply.h
    ${SRC}/polyhedron.h
    ${SRC}/ibfv.h
    ${SRC}/tmatrix.h
    ${SRC}/trackball.h
    ${SRC}/drawPoly.h
    ${SRC}/drawUtil.h
    ${SRC}/project1.h
    ${SRC}/glError.h
    ${SRC}/icMatrix.h
    ${SRC}/icVector.h
    ${SRC}/ply_io.h
    ${SRC}/project2.h
    ${SRC}/project3.h
    ${SRC}/outline.h
    ${SRC}/trace_view.h
    ${SRC}/ellipse_fit.h
    ${SRC}/virion_set.h
    ${SRC}/shape_model.h
    ${SRC}/inflate.h
    ${SRC}/spikes.h
)

add_executable(learnply ${SOURCES} ${HEADERS})

# the program switches to this folder at startup, so data/... paths always work
target_compile_definitions(learnply PRIVATE "SCIVIS_ROOT=\"${CMAKE_CURRENT_SOURCE_DIR}\"")

set(STB_INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/libraries/stb)

if(WIN32)
	set(FREEGLUT ${CMAKE_CURRENT_SOURCE_DIR}/libraries/freeglut-3.0.0)
	set(GLEW ${CMAKE_CURRENT_SOURCE_DIR}/libraries/glew-2.1.0)

	target_include_directories(learnply PRIVATE
		${FREEGLUT}/include
		${GLEW}/include
		${STB_INCLUDE}
	)

	target_link_directories(learnply PRIVATE
		${FREEGLUT}/lib
		${GLEW}/lib
	)

	target_link_libraries(learnply PRIVATE freeglut glew32)

    # copy DLLs next to the exe
    set(TO_COPY
        ${FREEGLUT}/bin/freeglut.dll
        ${GLEW}/bin/glew32.dll
    )

    add_custom_command(
        TARGET learnply POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
        ${TO_COPY}
        $<TARGET_FILE_DIR:learnply>
    )
else()
	find_package(OpenGL REQUIRED)
	find_package(GLUT REQUIRED)
	find_package(GLEW REQUIRED)

	target_include_directories(learnply PRIVATE
		${OPENGL_INCLUDE_DIRS}
        	${GLUT_INCLUDE_DIRS}
		${GLEW_INCLUDE_DIRS}
		${STB_INCLUDE}
	)
    
    target_link_libraries(learnply PRIVATE
        ${OPENGL_LIBRARIES}
        ${GLUT_LIBRARIES}
        GLEW::GLEW
    )

	# Silence OpenGL deprecation warnings on Mac
    if(APPLE)
        add_definitions(-DGL_SILENCE_DEPRECATION)
    endif()
endif()


# Visual Studio: startup project, working dir and default arguments
if(MSVC)
    set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT learnply)
    set_target_properties(learnply PROPERTIES
        VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        VS_DEBUGGER_COMMAND_ARGUMENTS "data/fun_shapes/simple_quad.ply data/cryoem/paper_fig3.png"
    )
endif()
