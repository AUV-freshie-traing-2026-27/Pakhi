#include <iostream>
#include <vector>
using namespace std;
using matrix = vector<vector<int>>;
 
matrix add (matrix A, matrix B){
	int n = A.size();
	matrix C(n, vector<int>(n));
for (int i=0; i<n; i++){
	for(int j=0; j<n; j++){
		C[i][j] = A[i][j] + B[i][j];
	}
} return C;
}
int main()
{
       matrix A	= {
	{1, 2, 3},
	{4, 5, 6},
	{7, 8, 9}};
matrix B = {
	{2, 4, 6},
	{1, 3, 5},
	{9, 8, 7}};
 matrix C = add(A, B);
int n = A.size();
for (int i=0; i<n; i++){
	for(int j=0; j<n; j++){
	cout << C[i][j] << " ";
	}
	cout <<"\n";
};
 return 0; 
 }

