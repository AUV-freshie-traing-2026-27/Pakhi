#include "matrix.hpp"

matrix::matrix(int r, int c){
	rows = r;
    cols = c;
    data = vector<vector<double>>(r, vector<double>(c, 0));
}

matrix::matrix(vector<vector<double>> values)
{   rows = values.size();
   cols = values.empty() ? 0 : values[0].size();
      data = values;
}

matrix matrix::operator+(const matrix& B) const {
    if (rows != B.rows || cols != B.cols) {
        cout << "Error: sizes must match for +\n";
        return matrix(0, 0);
    }
    matrix C(rows, cols);
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            C.data[i][j] = data[i][j] + B.data[i][j];
    return C;
}

matrix matrix::operator*(const matrix& B) const {
    if (cols != B.rows) {
        cout << "Error: sizes not compatible for *\n";
        return matrix(0, 0);
    }
    matrix C(rows, B.cols);
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < B.cols; j++)
            for (int k = 0; k < cols; k++)
                C.data[i][j] += data[i][k] * B.data[k][j];
    return C;
}


matrix matrix::inverse() const {
    if (rows != cols) {
        cout << "Error: matrix must be square\n";
        return matrix(0, 0);
    }
    int n = rows;
    matrix A = *this;
    matrix I(n, n);
    for (int i = 0; i < n; i++) I.data[i][i] = 1;

    for (int c = 0; c < n; c++) {
       
        int p = c;
        for (int r = c + 1; r < n; r++)
            if (A.data[r][c] * A.data[r][c] > A.data[p][c] * A.data[p][c])
                p = r;

       
        if (A.data[p][c] * A.data[p][c] < 1e-24) {
            cout << "Error: matrix is singular\n";
            return matrix(0, 0);
        }
        A.data[c].swap(A.data[p]);
        I.data[c].swap(I.data[p]);

        double d = A.data[c][c];
        for (int j = 0; j < n; j++) {
            A.data[c][j] /= d;
            I.data[c][j] /= d;
        }
        for (int r = 0; r < n; r++) {
            if (r == c) continue;
            double f = A.data[r][c];
            for (int j = 0; j < n; j++) {
                A.data[r][j] -= f * A.data[c][j];
                I.data[r][j] -= f * I.data[c][j];
            }
        }
    }
    return I;
}

void matrix::print() const {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) cout << data[i][j] << " ";
        cout << "\n";
    }
}
