import numpy as np

def lu_factor(A):
    n = A.shape[0]
    L = np.zeros((n, n))
    U = np.zeros((n, n))


    for i in range(n):

        L[i][i] = 1.0

        #Upper Triangular (U)
        for k in range(i, n):
            summ = sum(L[i][j] * U [j][k] for j in range(i))
            U[i][k] = A[i][k] - summ

        #Lower Triangular (L)
        for k in range(i+1, n):
            summ = sum(L[k][j] * U[j][i] for j in range(i))
            L[k][i] = (A[k][i] - summ) / U[i][i]

    return L, U


def forward_sub(L, b):
    n = L.shape[0]
    y = np.zeros(n)
    for i in range(n):
        y[i] = b[i] - np.dot(L[i, :i], y[:i])
    return y


def backward_sub(U, y):
    n = U.shape[0]
    x = np.zeros(n)
    for i in reversed(range(n)):
        x[i] = (y[i] - np.dot(U[i, i+1:], x[i+1:])) / U[i, i]
    return x

if __name__ == "__main__":
    n = int(input("Enter the size of the matrix (n): "))

    print("\nEnter the matrix A row by row (space-separated):")
    A = []
    for i in range(n):
        row = list(map(float, input(f"Row {i+1}: ").split()))
        A.append(row)
    A = np.array(A)

    print("\nEnter the vector b (space-separated):")
    b = np.array(list(map(float, input("b: ").split())))

    #LU decomposition
    L, U = lu_factor(A)

    print("\nMatrix A:")
    print(A)
    print("\nLower triangular matrix L:")
    print(L)
    print("\nUpper triangular matrix U:")
    print(U)

    # Solve Ax = b
    y = forward_sub(L, b)
    x = backward_sub(U, y)

    print("\nSolution vector x:")
    print(x)