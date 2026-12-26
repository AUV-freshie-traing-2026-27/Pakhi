#include "matrix.hpp"

void show(const vector<double>& x) {
    for (int i = 0; i < (int)x.size(); i++)
        cout << "  x" << i + 1 << " = " << x[i] << "\n";
}

int main() {
    matrix a({{2, 3}, {3, 4}});
    matrix b({{3, 5}, {9, 10}});

    cout << "A + B:\n";
    (a + b).print();
    cout << "A * B:\n";
    (a * b).print();
    cout << "Inverse of A:\n";
    a.inverse().print();

    matrix A({{2, 1}, {4, 3}});
    matrix L(0, 0), U(0, 0);
    vector<int> p;
    A.lu_decompose(L, U, p);
    cout << "L:\n"; L.print();
    cout << "U:\n"; U.print();
    cout << "p: " << p[0] << " " << p[1] << "\n";
    cout << "L * U ( A with its rows swapped):\n";
    (L * U).print();

    matrix B({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
    vector<double> x = B.solve({8, -11, -3});
    cout << "\nSolution of B x = b:\n";
    for (int i = 0; i < (int)x.size(); i++)
        cout << "x" << i + 1 << " = " << x[i] << "\n";

    matrix L2(0, 0), U2(0, 0);
    vector<int> p2;
    B.lu_decompose(L2, U2, p2);
    vector<double> y = B.forward_substitute(L2, p2, {1, 0, 0});
    vector<double> z = B.back_substitute(U2, y);
    cout << "\nSecond b = {1, 0, 0}: " << z[0] << " " << z[1] << " " << z[2] << "\n";

    cout << "\n--- LRU cache ---\n";
    LUCache cache(2);

    cout << "B, first b:\n";  show(cache.solve(B, {8, -11, -3}));
    cout << "B, second b:\n"; show(cache.solve(B, {1, 0, 0}));
    cout << "A:\n";           show(cache.solve(A, {3, 7}));
    cout << "a:\n";           show(cache.solve(a, {1, 2}));
    cout << "A again:\n";     show(cache.solve(A, {1, 1}));
    cache.printStats();
}
