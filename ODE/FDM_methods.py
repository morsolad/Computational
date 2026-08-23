import numpy as np
import matplotlib.pyplot as plt

#ODE method that estimaes the next point in your equation using the gradient equation/data 
#gradient method needs to be know analytically
#starting and end points are in index number
def eulerMethod(xAxis,initalValue, startingPoint=0, endingPoint= None):

    if endingPoint == None:
        xAxis=xAxis[startingPoint:]
        solution=np.zeros(len(xAxis))
    else:
        xAxis=xAxis[startingPoint:endingPoint]
        solution=np.zeros(len(xAxis))

    solution[0]=initalValue

    stepSize=xAxis[1:]-xAxis[:-1]
    #iterating through the data 
    for i in range(startingPoint, len(solution)-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValue = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm

    return solution
#when we just have a set of data for the gradient we are just doing normal integration ie dx/dt=f(t) its only f(t) as thats when we take the data we cant chnage 2 varibles at once!

#instability caused by leafrogging over data points worse than lagrange polynomials
def leapfrog(xAxis,initalValue):
    solution=np.zeros(len(xAxis))
    stepSize=xAxis[1:]-xAxis[:-1]
    leap=1
    #generating the first point via eulers method
    solution[0:leap+1]=eulerMethod(xAxis,initalValue,0,leap+1)

    #iterating through the data 
    for i in range(leap, len(xAxis)-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValue = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i-1] + 2*gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm
    return solution


#so far for constant step size only and so far for only order 2 ,4 as the weight change otherwise 
#instability caused by lagrange polynomaical weighting
def AB(xAxis, initalValue, order):
    solution=np.zeros(len(xAxis))
    stepSize=xAxis[1:]-xAxis[:-1]
    leap=order-1
    #generating the first point via eulers method
    solution[0:leap+1]=eulerMethod(xAxis,initalValue,0,leap+1)


    #iterating through the data 
    for i in range(leap, len(xAxis)-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValues = Gradientequation(xAxis[i-leap:i+1],solution[i-leap:i+1]) # This might need to be chnaged depending on the equation were solving
        if order==2:
            iterativeTerm = solution[i]+0.5*(3*gradientValues[1] - gradientValues[0])*stepSize[i]
        else:
            iterativeTerm = solution[i]+(1/24)*(55*gradientValues[3]- 59*gradientValues[2]+37*gradientValues[1]-9*gradientValues[0])*stepSize[i]

        solution[i+1]=iterativeTerm
    return solution

#ODE dont follow a linear path you need to calculate data from your equation one step at a time
def Gradientequation(xValue,yValue):
    return yValue*np.cos(xValue)


xAxis=np.linspace(0,20,2000)
solution=leapfrog(xAxis, 10)
solution_2=eulerMethod(xAxis, 10)
solution_3=AB(xAxis,10,2)
plt.plot(xAxis,solution_2)
plt.plot(xAxis,solution_3)
plt.plot(xAxis,solution)
plt.show()