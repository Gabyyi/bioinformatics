# calculate the transpose matrix for each one 

# observed 
# s0=ACGTATCGATTCGATATCATACACGTAT

# Tr ft+ = counts(D ft+)/counts(N f+)

#                     to t
# f    (+)       A      C       G       T
# r    A       0.00    0.33    0.00    0.67
# o    C       0.33    0.00    0.67    0.00
# m    G       0.50    0.00    0.00    0.50
# f    T       0.50    0.38    0.00    0.13

# expected 
# s1=ACGTAATCCTATCTTACTATTCTACTCAGTCCC

# Tr ft- = counts(D ft-)/counts(N f-)

#                         to t
# f    (-)       A      C       G       T
# r    A       0.13    0.38    0.13    0.38
# o    C       0.10    0.30    0.10    0.50
# m    G       0.00    0.00    0.00    1.00
# f    T       0.42    0.42    0.00    0.17

# LLM=log2(observed/expected)=log2(p_i+1,j+1/b_i+1,j+1)

import math

s0 = "ACGTATCGATTCGATATCATACACGTAT"
s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"

bases = "ACGT"


def transition_matrix(sequence):
    matrix = [
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0]
    ]

    for i in range(len(sequence) - 1):
        f = bases.index(sequence[i])
        t = bases.index(sequence[i + 1])

        matrix[f][t] += 1

    for i in range(4):
        total = sum(matrix[i])

        for j in range(4):
            if total != 0:
                matrix[i][j] = round(matrix[i][j] / total + 0.000000001, 2)

    return matrix

def log_likelihood_matrix(observed, expected):
    matrix = [
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0]
    ]

    for i in range(4):
        for j in range(4):

            p = observed[i][j]
            b = expected[i][j]

            if p == 0:
                p = 1e-18

            if b == 0:
                b = 1e-18

            matrix[i][j] = math.log2(p / b)

    return matrix

def print_matrix(matrix):
    print("       A       C       G       T")

    for i in range(4):
        print(bases[i], end=" ")

        for j in range(4):
            print(f"{matrix[i][j]:7.2f}", end=" ")

        print()

observed = transition_matrix(s0)
expected = transition_matrix(s1)

llm = log_likelihood_matrix(observed, expected)

print("Observed matrix:")
print_matrix(observed)

print("\nExpected matrix:")
print_matrix(expected)

print("\nLog-Likelihood Matrix:")
print_matrix(llm)