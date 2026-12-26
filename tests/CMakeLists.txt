add_executable(polynomials_tests
        polynomials_tests.cpp
)

add_executable(elliptic_curves_tests
        elliptic_curves_tests.cpp
)

add_executable(quartic_to_weierstrass_tests
        quartic_to_weierstrass_tests.cpp
)

target_include_directories(polynomials_tests
        PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../include
)

target_link_libraries(polynomials_tests
        PRIVATE
        polynomials
)

target_link_libraries(elliptic_curves_tests
        PRIVATE
        polynomials
)

target_include_directories(quartic_to_weierstrass_tests
        PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../include
)

add_test(NAME polynomials_tests COMMAND polynomials_tests)
add_test(NAME elliptic_curves_tests COMMAND elliptic_curves_tests)
add_test(NAME quartic_to_weierstrass_tests COMMAND quartic_to_weierstrass_tests)
