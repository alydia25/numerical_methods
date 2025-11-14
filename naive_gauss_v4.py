def gauss_partial_pivot(mat, sol):
    n = len(mat)

    #forward elimination
    for k in range(n - 1):

        #partial pivoting
        #find index of largest pivot in column k (from row k downward)
        max_row = max(range(k, n), key=lambda i: abs(mat[i][k]))
        if mat[max_row][k] == 0:
            raise ValueError("Matrix is singular or nearly singular")

        #swap rows if needed
        if max_row != k:
            mat[k], mat[max_row] = mat[max_row], mat[k]
            sol[k], sol[max_row] = sol[max_row], sol[k]

        #eliminate below pivot
        for i in range(k + 1, n):
            factor = mat[i][k] / mat[k][k]
            for j in range(k, n):
                mat[i][j] -= factor * mat[k][j]
            sol[i] -= factor * sol[k]

    #back substitution
    x = [0] * n
    for i in range(n - 1, -1, -1):
        sum_matx = sum(mat[i][j] * x[j] for j in range(i + 1, n))
        if mat[i][i] == 0:
            raise ValueError("Zero pivot encountered in back substitution")
        x[i] = (sol[i] - sum_matx) / mat[i][i]

    return x

#asking for input/setting the matrix and solutions
mat = []
sol = []

equ_num = int(input("Enter the numnber of equations (seperated by space): "))
for i in range(equ_num):
    row = list(map(float, input(f"Row {i+1}: ").split()))
    mat.append(row)

print("Enter the solution (seperated by space): ")
sol = list(map(float, input().split()))

solution = gauss_partial_pivot(mat, sol)
print("Solution: ", solution)


#next step: handle zero pivot case to look for row below that may have non zero entry and row swap

#implement normal partial pivot (largest pivot in column, swap rows and carry on)

#Get L U facotriziation/decomp out of naive gauss