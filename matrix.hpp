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
};

