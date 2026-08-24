import numpy as np
import algmethods as am

matrix=np.array([[0.2,0.2,0.3],
                 [0.1,0.3,0.3],
                 [0.1,0.2,0.4]])


B_matrix=[1,2,3]
det=am.determent(matrix)
Ev=am.largestEigenvalue(matrix)
print(Ev)
what=am.gaussSeidelRelaxation(matrix,B_matrix,15)
print(what)

#soltution= am.Diagonal_solver(matrix, B_matrix)
#print(soltution)