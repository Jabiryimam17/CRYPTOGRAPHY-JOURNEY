add_executable(polynomials_tests
        polynomials_tests.cpp
)

add_executable(elliptic_curves_tests
        elliptic_curves_tests.cpp
)

add_executable(quartic_to_weierstrass_tests
        quartic_to_weierstrass_tests.cpp
)

add_executable(two_char_tests
        two_char_tests.cpp
)

add_executable(singular_curves_tests
        singular_curves_tests.cpp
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

target_include_directories(two_char_tests
        PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../include
)

target_include_directories(singular_curves_tests
        PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../include
)

add_test(NAME polynomials_tests COMMAND polynomials_tests)
add_test(NAME elliptic_curves_tests COMMAND elliptic_curves_tests)
add_test(NAME quartic_to_weierstrass_tests COMMAND quartic_to_weierstrass_tests)
add_test(NAME two_char_tests COMMAND two_char_tests)
add_test(NAME singular_curves_tests COMMAND singular_curves_tests)

add_executable(matrix_tests
        matrix_tests.cpp
)

target_link_libraries(matrix_tests
        PRIVATE
        polynomials
)

add_test(NAME matrix_tests COMMAND matrix_tests)
