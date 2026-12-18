#include <iostream>
#include <vector>
using namespace std;

class matrix {
public:
    int rows, cols;
    vector<vector<double>> data;

    matrix(int r, int c);                  
    matrix(vector<vector<double>> values); 
    
    matrix operator+(const matrix& B) const;
    matrix operator*(const matrix& B) const;
    matrix inverse() const;
    void print() const;
    bool lu_decompose(matrix& L, matrix& U, vector<int>& p) const;
    vector<double> forward_substitute(const matrix& L, const vector<int>& p,
                                      const vector<double>& b) const;
    vector<double> back_substitute(const matrix& U, const vector<double>& y) const;
    vector<double> solve(vector<double> b) const;
};

