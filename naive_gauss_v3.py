#naive gaussian elimination

def naive_gauss(mat, sol):

    n = len(mat)
    #forward elim
    for k in range(n - 1):
        for i in range(k + 1, n):

            #handle zero pivot case to look for row below that may have non zero entry and row swap
            if mat[k][k] == 0:
                for i in range(k+1, n):
                    if mat[i][k] != 0:
                        mat[k], mat[i] = mat[i], mat[k]
                        sol[k], sol[i] = sol [i], sol[k]
                        break
            else:
                raise ValueError("Division by Zero")
            factor = mat[i][k] / mat[k][k]

            for j in range(k, n):
                mat[i][j] -= factor * mat[k][j]
            sol[i] -= factor * sol[k]

    #back sub
    x = [0] * n
    for i in range(n - 1, -1, -1):
        sum_matx = sum(mat[i][j] * x[j] for j in range(i + 1, n))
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

solution = naive_gauss(mat, sol)
print("Solution: ", solution)


#next step: handle zero pivot case to look for row below that may have non zero entry and row swap

#implement normal partial pivot (largest pivot in column, swap rows and carry on)