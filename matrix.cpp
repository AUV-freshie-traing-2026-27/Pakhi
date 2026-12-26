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

int findpivot(const matrix& U, int c){
	int best = c;
	for (int r = c + 1; r < U.rows; r++)
		if(U.data[r][c] * U.data[r][c] > U.data[best][c] * U.data[best][c])
			best = r;
	return best;
}

bool matrix::lu_decompose(matrix& L, matrix& U, vector<int>& p) const {
    if (rows != cols) {
        cout << "Error: matrix must be square\n";
        return false;
    }
    int n = rows;
 
    U = *this;                        
    L = matrix(n, n);               
    for (int i = 0; i < n; i++) L.data[i][i] = 1;
    p = vector<int>(n);                     
    for (int i = 0; i < n; i++) p[i] = i;
 
    for (int c = 0; c < n; c++) {           
 
       
        int best = findpivot(U, c);
        if (U.data[best][c] * U.data[best][c] < 1e-24) {
            cout << "Error: matrix is singular\n";
            return false;
        }
 
        
        if (best != c) {
            U.data[c].swap(U.data[best]); 
            int t = p[c]; p[c] = p[best]; p[best] = t;  
            for (int j = 0; j < c; j++) {  
                double s = L.data[c][j];
                L.data[c][j] = L.data[best][j];
                L.data[best][j] = s;
            }
        }
 
        
        for (int r = c + 1; r < n; r++) {
            double m = U.data[r][c] / U.data[c][c];   
            L.data[r][c] = m;                        
            for (int j = c + 1; j < n; j++)
                U.data[r][j] -= m * U.data[c][j];   
            U.data[r][c] = 0;
        }
    }
    return true;
}


//Ly=Pb
vector<double> matrix::forward_substitute(const matrix& L, const vector<int>& p,
                                          const vector<double>& b) const {
    int n = L.rows;
    vector<double> y(n);
    for (int i = 0; i < n; i++) {
        y[i] = b[p[i]];                
        for (int j = 0; j < i; j++)
            y[i] -= L.data[i][j] * y[j];
    }
    return y;
}
 
//Ux=y
vector<double> matrix::back_substitute(const matrix& U, const vector<double>& y) const {
    int n = U.rows;
    vector<double> x(n);
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++)
            x[i] -= U.data[i][j] * x[j];    
        x[i] /= U.data[i][i];             
    }
    return x;
}
 
//final solution
vector<double> matrix::solve(vector<double> b) const {
    if ((int)b.size() != rows) {
        cout << "Error: b must have " << rows << " entries\n";
        return vector<double>();
    }
    matrix L(0, 0), U(0, 0);
    vector<int> p;
    if (!lu_decompose(L, U, p)) return vector<double>();    
    vector<double> y = forward_substitute(L, p, b);        
    return back_substitute(U, y);                         
}
// ======================= LRU CACHE =======================

bool matrix::operator==(const matrix& B) const {
    if (rows != B.rows || cols != B.cols) return false;
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            if (data[i][j] != B.data[i][j]) return false;
    return true;
}

LUCache::LUCache(int cap) : capacity(cap), clock(0), hits(0), misses(0) {}

int LUCache::find(const matrix& A) const {
    for (int i = 0; i < (int)entries.size(); i++)
        if (entries[i].key == A) return i;
    return -1;
}

void LUCache::evictOldest() {
    int oldest = 0;
    for (int i = 1; i < (int)entries.size(); i++)
        if (entries[i].lastUsed < entries[oldest].lastUsed) oldest = i;
    cout << "  (cache full: removing least recently used entry)\n";
    entries.erase(entries.begin() + oldest);
}

vector<double> LUCache::solve(const matrix& A, const vector<double>& b) {
    if ((int)b.size() != A.rows) {
        cout << "Error: b must have " << A.rows << " entries\n";
        return vector<double>();
    }
    clock++;
    int i = find(A);

    if (i != -1) {                  
        hits++;
        entries[i].lastUsed = clock;
        cout << "  cache hit\n";
    } else {                           
        misses++;
        cout << "  cache miss\n";
        matrix L(0, 0), U(0, 0);
        vector<int> p;
        if (!A.lu_decompose(L, U, p)) return vector<double>();

        if ((int)entries.size() == capacity) evictOldest();
        LUEntry e = {A, L, U, p, clock};
        entries.push_back(e);
        i = entries.size() - 1;
    }

    vector<double> y = A.forward_substitute(entries[i].L, entries[i].p, b);
    return A.back_substitute(entries[i].U, y);
}

void LUCache::printStats() const {
    cout << "hits = " << hits << ", misses = " << misses
         << ", stored = " << entries.size() << "/" << capacity << "\n";
}
