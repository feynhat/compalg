# compalg
A simple computer algebra system written in C

### Written as part of AM9563 - Computer Algebra

## Build instructions

Run make:

    make

To test Buchberger's algorithm:

    $ ./build/buchberger_test < examples/gb/two_sided_orthonormal_4.in
    > ...
    > Time: 45.537 s

To test F4:

    $ ./build/f4_gb_test < examples/gb/two_sided_orthonormal_4.in
    > ...
    > Time: 4.435 s
