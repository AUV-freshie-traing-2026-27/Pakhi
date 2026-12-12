#include "matrix.hpp"

int main() {
    matrix A({{4, 7}, {2, 6}});
    matrix B({{1, 2}, {3, 4}});

    cout << "A + B:\n";
    (A + B).print();
    cout << "A * B:\n";
    (A * B).print();
    cout << "Inverse of A:\n";
    A.inverse().print();
}
