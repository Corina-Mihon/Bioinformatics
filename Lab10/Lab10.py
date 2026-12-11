# -*- coding: utf-8 -*-
"""

@author: Corina
"""

import numpy as np
import matplotlib.pyplot as plt

s0 = "ACGTATCGATTCGATATCATACACGTAT"
s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"

bases = "ACGT"

def transition_matrix(seq):
    matrix = np.zeros((4, 4))

    for a, b in zip(seq, seq[1:]):
        i = bases.index(a)
        j = bases.index(b)
        matrix[i, j] += 1

    matrix += 1

    return matrix / matrix.sum(axis=1, keepdims=True)


# Transition probability matrices
p0 = transition_matrix(s0)
p1 = transition_matrix(s1)

# Log-likelihood matrix
llm = np.log2(p1 / p0)

print("Transition Matrix S0:")
print(np.round(p0, 3))

print("\nTransition Matrix S1:")
print(np.round(p1, 3))

print("\nLog-Likelihood Matrix:")
print(np.round(llm, 3))


fig, axes = plt.subplots(1, 3, figsize=(15, 4))

matrices = [p0, p1, llm]
titles = ["Transition S0", "Transition S1", "Log-Likelihood Matrix"]

for ax, matrix, title in zip(axes, matrices, titles):
    ax.imshow(matrix, cmap="coolwarm")

    ax.set_xticks(range(4), list(bases))
    ax.set_yticks(range(4), list(bases))
    ax.set_xlabel("Next nucleotide")
    ax.set_ylabel("Current nucleotide")
    ax.set_title(title)

    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{matrix[i, j]:.2f}",
                    ha="center", va="center")

plt.tight_layout()
plt.show()