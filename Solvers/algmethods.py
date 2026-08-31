import sys
import os

# Adds the parent directory to the system path
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import Differentiation.Diff as df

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
    if np.shape(Matrix)[0]==1:
        return Matrix[0, 0]
    if np.shape(Matrix)[0]==2:
        return (Matrix[0,0]*Matrix[1,1]-Matrix[1,0]*Matrix[0,1])

    for j in range(len(Matrix)):
        minor = np.delete(Matrix,0,0)
        minor = np.delete(minor,j,1)
        det += ((-1)**j) * Matrix[0, j] * determent(minor)
    return det


def cofactor_minor(Matrix,B_vector,inverse=False):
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
    if inverse==True:
        return inverse_matrix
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

        for i in range(j+1,size):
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
        solution = new
    return solution

#efficient reperentatoin one 
def gaussSeidelRelaxation(Matrix, bVector, relaxParam=1):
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


#if we want it to run of multiple points simultenaously we will need to add array masking 
#currently only for continious functoins
def Bisection(Bracket):

    eps=100
    #done this so we can have an easier time vectorizing if we want to
    BracketLeft=Bracket[:-1]
    BracketRight = Bracket[1:]

    data = Equ(Bracket)
    dataLeft=data[:-1]
    dataRight=data[1:]
    #checking oposite sign of initaal bracket
    if np.abs(dataLeft)+np.abs(dataRight)!=np.abs(dataLeft+dataRight):
        midpoint=(BracketLeft+BracketRight)/2
        eps=BracketLeft-BracketRight
    else:
        print("Not bracket")

    while np.abs(eps)> 1e-14:
        dataPoint = Equ(midpoint)
        #EDGE CASE WE LAND ON IT
        if dataPoint==0:
            return midpoint

        if np.abs(dataLeft)+np.abs(dataPoint)!=np.abs(dataLeft+dataPoint):
            dataRight=dataPoint
            BracketRight=midpoint
            midpoint=(BracketLeft+midpoint)/2
        else:
            dataLeft=dataPoint
            BracketLeft=midpoint
            midpoint=(midpoint+BracketRight)/2
        eps=eps/2
    return midpoint[0] # this as its a list as we set up for vectorization but are only testing with singular

#this needs an analytic solution of the derative
def newtonRaphson(inital=0):
    eps=100
    while np.abs(eps)>1e-14:

        value=Equ(inital)
        grad=equGrad(inital)

        temp=inital
        inital = inital -value/grad

        eps=inital-temp
    return inital

#needs two points to start so needs to use 
def Secant(xValues):
    eps=100
    while eps>1e-14:
        gradient = (Equ(xValues[1])-Equ(xValues[0]))/(xValues[1]-xValues[0])
        newValue=xValues[1]-Equ(xValues[1])*1/gradient
        xValues = np.append(xValues,newValue)
        xValues = np.delete(xValues,0)
        eps=xValues[1]-xValues[0]
    return xValues[1]


#uses continous EQU but not EQU grad
def newtonRaphsonMulti(inital, gradKnown=False):
    numVaribles = len(inital)
    eps=100

    if gradKnown==False:
        initalRow = inital
        while eps>1e-14:
            data=EquMulti(initalRow) # passed in as an array where each element is a different varible
 
            stepMatrix = initalRow+1e-10*np.identity(numVaribles) # This works as inital row is an array and pyhton broadcasting adds the array to evey row of the matrix
            dataStep = EquMulti(stepMatrix) # passed in as a matrix where each coloum is a vairbale and rows are the set of them with one chnaged
                                            # This is output as a array where each elemnt is a different equatinon

            jacobain = (dataStep-data[:,None])/1e-10# data step is a matrix where row rpesentes equation an coloum vairble so we have to make it a colum vector so that it subtracts from each coloum and not each row 
                                                    #python broadcasting subtracts it from every coloum

            #have to pass in random b vector so equaiton works
            step = LU_decomp_doo(jacobain, -data)+initalRow

            temp=initalRow
            initalRow = step                                              # before you had data as a coloum vector so it was output a coloum vector but inital row was just an array so when subtracting youd do funky stuff
            eps=np.max(np.abs(initalRow-temp))


    return initalRow
#so you can go two ways really proper coloum vectors and matrix multiplcaitions or use arrays as rows and coloums depending on contect


# you need n equations to solve for n root findings
import numpy as np

def EquMulti(value):
    x0,x1,x2 = value.T
    # have to use .T here as othwrise x0 ect would tkae the rows wihchi would mix togeather different varibles
    #.T on a array does nothing so  it stil pulls each element out on its own for that
    #before you were indivudully going between each coloum taking all rows 

    eq1 = x1 * np.cos(x0) 
    eq2 = x0**2 + x1**2 - 4 
    eq3 = x2**2 + x1**2 - 4*x1
    
    return np.array([eq1, eq2,eq3])
#This right now when putting in a array reutnrs a array with the equation outputs for matriceies it reutns a matrix with funcitons as rows and time stpes/different vairbles to differenate with as coloums
#thidmight be useful for multivairate interpoaltion



#ODE dont follow a linear path you need to calculate data from your equation one step at a time
def Equ(value):
    return value*np.cos(value)

def equGrad(value):
    return np.cos(value)-value*np.sin(value)


xAxis=np.linspace(1,100,100)
print(newtonRaphsonMulti(np.array([2,2,1])))


root_2=Secant([1,1.5])
print(root_2)

root=Bisection(np.array([1,2]))
print(root)

root_3= newtonRaphson(1)
print(root_3)