import numpy as np

#function to solve Ax=b where A is a diagonal matrix
def Diagonal_solver(Matrix,b_vector):
    diagnoal=np.diagonal(Matrix)
    solution=b_vector/diagnoal
    return solution

#function to solve Ax=b where A is a lower diagonal matrix
def lower_diag(Matrix, B_vector):

    size=len(B_vector)
    solution=np.zeros(size)

    diag=np.diagonal(Matrix)
    solution[0]=B_vector[0]/diag[0]

    for i in range(1,size):
        temp=np.dot(Matrix[i,:i], solution[:i])
        solution[i]=(B_vector[i]-temp)/diag[i]
    return solution

#function to solve Ax=b where A is a upper diagonal matrix

def upper_diag(Matrix, B_vector):
    size=len(B_vector)
    solution = np.zeros(size)

    diag=np.diagonal(Matrix)
    solution[size-1]=(B_vector[size-1]/diag[size-1])
    #its size-2 as size is one greater than the max index and then we define the final value already, its -1 for the end so it stops at 0
    for i in range(size-2,-1,-1):
        temp=np.dot(Matrix[i,i:],solution[i:])
        solution[i]=((B_vector[i]-temp)/diag[i])
    return solution



def determent(Matrix):
    det=0
    if np.shape(Matrix)[0]==2:
        return (Matrix[0,0]*Matrix[1,1]-Matrix[1,0]*Matrix[0,1])

    for j in range(len(Matrix)):
        minor = np.delete(Matrix,0,0)
        minor = np.delete(minor,j,1)
        det += ((-1)**j) * Matrix[0, j] * determent(minor)
    return det


def cofactor_minor(Matrix,B_vector):
    rows=np.shape(Matrix)[0]
    cofac=np.zeros((rows,rows))
    for i in range(rows):
        for j in range(rows):
            minor = np.delete(Matrix,i,0)
            minor = np.delete(minor,j,1)
            det=determent(minor)
            cofac[i,j]=det*(-1)**(i+j)
    det=np.dot(cofac[0],Matrix[0])
    inverse_matrix=np.transpose(cofac*(1/det))
    Solution = np.matvec(inverse_matrix, B_vector)
    return Solution


def LU_decomp_doo(Matrix,B_matrix):
    size=len(Matrix)
    L=np.zeros((size,size))
    U=np.zeros((size,size))
    x=np.zeros(size)
    np.fill_diagonal(L,1)

    for j in range(0,size):
        for i in range(0,j+1):
            U[i,j]=Matrix[i,j]-np.dot(L[i,:i], U[:i, j])

        for i in range(0,size):
            L[i,j]=(1/U[j,j])*(Matrix[i,j]-np.dot(L[i, :j], U[:j, j]))

    sol=lower_diag(L,B_matrix)
    sol=upper_diag(U,sol)
    return sol



#interative metohds
#needs to be diagoanlly dominat
def Jacobi(Matrix,bVector):
    eps=100

    solution=np.zeros(len(bVector))


    DMatrix = np.diag(Matrix)
    diagDom=Gerschgorin(Matrix) # checking for dominance of diagnoals
    mask= np.abs(DMatrix)<np.abs(diagDom)
    if mask.all():
        print("Not diag dominant")
    
    inverseD = 1/DMatrix    # rekon its faster than making d a matrix and then subtracting 

    sMatrix=Matrix.copy()    #have to copy as to not rmove the 0s outside the functoin
    np.fill_diagonal(sMatrix,0)

    while eps>1e-14:
        new= inverseD * (bVector - sMatrix @ solution)
        eps=stopCrit(new,solution)
        solution = inverseD * (bVector - sMatrix @ solution)
    return solution

#efficient reperentatoin one 
def gaussSeidelRelaxation(Matrix, bVector, N, relaxParam=1):
    eps=100

    solution=np.zeros(len(bVector))


    DMatrix = np.tril(Matrix,k=-1)
    matrixDiag=np.diag(np.diag(Matrix)) # double to make it a diagnal matrix instead of a vector
    DMatrix+=relaxParam*matrixDiag
    SMatrix= Matrix-DMatrix


    while eps>1e-14:
        rhs = bVector-SMatrix @ solution
        new= lower_diag(DMatrix,rhs)
        eps=stopCrit(new,solution)
        solution=new
    return solution


#can be used to find the smallest 
def largestEigenvalue(Matrix):

    vector=np.random.uniform(-1,1,len(Matrix))
    eps=100
    maxIterations=50000 # to precent closely packed e values causing a infinate loop

    while eps>1e-14 and maxIterations!=0:
        old=vector
        vector = Matrix@vector
        vector = vector/np.sqrt(np.dot(vector,vector))
        eps = stopCrit(vector,old)
        maxIterations-=1

    eigenValue= np.dot(vector,Matrix@vector)

    return eigenValue


#dosnet work with closely packed e values 
def allEvalues(Matrix):

    size=len(Matrix)
    Evalues=np.zeros(size)

    evalueRange = np.diag(Matrix)+Gerschgorin(Matrix)


    for i in range(0,size):
        shift=evalueRange[i]*np.identity(size) #making idenity times shift
        shiftMatrix=Matrix-shift
        matrixinv = np.linalg.inv(shiftMatrix) # using this as havent made inverse finders
        Evalues[i] = 1/largestEigenvalue(matrixinv)+evalueRange[i]
    return Evalues


def stopCrit(new,old):
    return np.dot(new-old,new-old)/np.dot(old,old)

def Gerschgorin(Matrix):
    #this calculates the sums of each row andsubtracts the diag or that row
    return np.sum(np.abs(Matrix),axis=1)-np.abs(np.diag(Matrix))
