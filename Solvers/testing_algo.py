import numpy as np
import algmethods as am

matrix=np.array([[0.8,0.2,0.3],
                 [0.4,0.9,0.3],
                 [0.1,0.4,0.7]])


B_matrix=[1,2,3]
det=am.determent(matrix)
Ev=am.largestEigenvalue(matrix)
print(Ev)
print(am.allEvalues(matrix))
what=am.gaussSeidelRelaxation(matrix,B_matrix,50)
print(what)

#soltution= am.Diagonal_solver(matrix, B_matrix)
#print(soltution)