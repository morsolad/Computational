import numpy as np
import matplotlib.pyplot as plt

#ODE method that estimaes the next point in your equation using the gradient equation/data 
#gradient method needs to be know analytically
#starting and end points are in index number
#reutrns current point plus all wanted predicted points after
def eulerMethod(gradient_func,xAxis,initalValue, startingPoint=0, endingPoint= None):


    if endingPoint == None:
        xAxis=xAxis[startingPoint:]
        solution=np.zeros([len(xAxis),len(initalValue)])
        size=len(solution)
    else:
        xAxis=xAxis[startingPoint:endingPoint]
        solution=np.zeros([len(xAxis),len(initalValue)])
        size=len(solution)

    solution[0]=initalValue

    stepSize=xAxis[1:]-xAxis[:-1]
    #iterating through the data 
    for i in range(0, size-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValue = gradient_func(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm

    return solution
#when we just have a set of data for the gradient we are just doing normal integration ie dx/dt=f(t) its only f(t) as thats when we take the data we cant chnage 2 varibles at once!

#instability caused by leafrogging over data points worse than lagrange polynomials
#also error in even odd index casued by leapfroggifing cause of Eulermethod used to initlaise is first order
def leapfrog(gradient_func,xAxis,initalValue):
    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    stepSize=xAxis[1:]-xAxis[:-1]
    leap=1
    #generating the first point via eulers method
    solution[0:leap+1]=runegeKuttaFourth(gradient_func, xAxis[0:leap+1], initalValue)

    #iterating through the data 
    for i in range(leap, size-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValue = gradient_func(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i-1] + 2*gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm
    return solution


#so far for constant step size only and so far for only order 2 ,4 as the weight change otherwise 
#instability caused by lagrange polynomaical weighting
def AB(gradient_func, xAxis, initalValue, order):

    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    gradientList=np.zeros([size,numVaribles])


    stepSize=xAxis[1:]-xAxis[:-1]
    leap=order-1
    #generating the first point via eulers method
    solution[0:leap+1]=runegeKuttaFourth(gradient_func, xAxis[0:leap+1], initalValue)
    gradientList[0:leap+1]=gradient_func(xAxis[0:leap+1],solution[0:leap+1]) # have to use use axis as otherise doing matrix multiplciation


    #iterating through the data 
    for i in range(leap, size-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValues = gradient_func(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        gradientList[i]=gradientValues
        if order==2:
            iterativeTerm = solution[i]+0.5*(3*gradientList[i] - gradientList[i-1])*stepSize[i]
        else:
            iterativeTerm = solution[i]+(1/24)*(55*gradientList[i]- 59*gradientList[i-1]+37*gradientList[i-2]-9*gradientList[i-3])*stepSize[i]

        solution[i+1]=iterativeTerm
    return solution

#ODE dont follow a linear path you need to calculate data from your equation one step at a time
#not oslving the matrix equaitons as intensitve for implici
#second order to chnage to firstust chnage the equaiton in the final itterative term
#can make it higher order need to use AM followed by a new weighting in the final calculaiton here

def predictorCorrector(gradient_func, xAxis,initalValue):

    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    solution[0]=initalValue
    stepSize=xAxis[1:]-xAxis[:-1]

    #iterating through the data 
    for i in range(0, size-1):
        #prediction using euler method
        gradientPredict = gradient_func(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + gradientPredict*stepSize[i]

        gradientCorrect = gradient_func(xAxis[i+1],iterativeTerm) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + 1/2*(gradientCorrect+gradientPredict)*stepSize[i]
        solution[i+1]=iterativeTerm
    return solution
#when we just have a set of data for the gradient we are just doing normal integration ie dx/dt=f(t) its only f(t) as thats when we take the data we cant chnage 2 varibles at once!


#explicit single step method, at the moment 2nd order only 
def runegeKuttaSecond(gradient_func, xAxis, initalValue, alpha):
    print(alpha)
    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size, numVaribles])
    solution[0]=initalValue

    stepsize=xAxis[1:]-xAxis[:-1]

    for i in range(0, size-1):
        graidentA= gradient_func(xAxis[i],solution[i])

        predictor = solution[i]+graidentA*stepsize[i]*alpha

        gradientB = gradient_func(xAxis[i]+alpha*stepsize[i],predictor)

        solution[i+1] = solution[i]+ (1/(2*alpha))*((2*alpha-1)*graidentA+gradientB)*stepsize[i]
    return solution


def runegeKuttaFourth(gradient_func,xAxis, initalValue): #works for multivairble inital value needs to be a list

    size=len(xAxis)
    numVaribles=len(initalValue)
    solution=np.zeros([size,numVaribles])
    solution[0]=initalValue
    stepsize=xAxis[1:]-xAxis[:-1]

    for i in range(0, size-1):
        graidentA= gradient_func(xAxis[i],solution[i])

        predictor = solution[i]+graidentA*stepsize[i]*0.5
        gradientB = gradient_func(xAxis[i]+0.5*stepsize[i],predictor)

        corrector = solution[i]+gradientB*stepsize[i]*0.5
        gradientC = gradient_func(xAxis[i]+0.5*stepsize[i],corrector)

        estimatedNextPoint = solution[i]+gradientC*stepsize[i]
        gradientD = gradient_func(xAxis[i+1],estimatedNextPoint)

        solution[i+1] = solution[i]+ (1/6)*(graidentA+2*gradientB+2*gradientC+gradientD)*stepsize[i]
    return solution




#these so far are only for 1 variable where all initval values are at the same time t 

#one at start time and one at end time
#inital values and end values are arrys of inital points where None represnets no data there
#currently only works for guessing the start point of the second varible
#could add checking for type of BVP with where is nan
def shootingTwo(gradient_func,xAxis,intialValue,endValue):
    intialValue = np.array(intialValue)
    endValue = np.array(endValue)
    Target=endValue


    #need 2 guesses to use the secant method
    guesses=np.zeros(2)
    rootpoint=np.zeros(2)

    eps=100

    for i in range(0,2):

        guesses[i] = np.random.rand()

        #can update the inital value matrix as the ones we know dont chnage but for endvalues we have to be carful to not chnage our contraint
        intialValue[1] = guesses[i]
        endValue = runegeKuttaFourth(gradient_func,xAxis,intialValue)[-1]
        rootpoint[i] = endValue[1] - Target[1] # making the 2 points to start with takingf the guessed part of the estimate and adding it ot a list
        #if you ahve different types of problems ie end and start defined for one varible but none the other chnage the indexes here 
    while eps>1e-14:

        #the data for f that we are find the root of is the equation of rootpoint 
        gradient = (rootpoint[1]-rootpoint[0])/(guesses[1]-guesses[0])
        newValue = intialValue[1]-rootpoint[1]*1/gradient
        #caluting the gradient of the guessed data and calutng a new point

        intialValue[1] = newValue # updating the values for guesses and intial points 
        guesses[0] = guesses[1]
        guesses[1] = newValue

        eps=np.abs(guesses[1]-guesses[0])

        #calcuting the new end points   and repeating
        endValue = runegeKuttaFourth(gradient_func,xAxis,intialValue)[len(xAxis)-1]
        rootpoint[0] = rootpoint[1]
        rootpoint[1] = endValue[1]-Target[1]
    return intialValue
             
        
#we are findthe the starting point where the error is minimsed so starting point is our xaxis

def Gradientequation(xValue,yValue): 
    u, v = yValue.T
    
    # Damping coefficient (acts like friction/air resistance)
    # The higher the number, the faster the wave dies down.
    damping = 0.1 
    
    # u is position, v is velocity
    du_dx = v
    # We subtract the damping term based on velocity
    dv_dx = -u - damping * v 
    
    return np.array([du_dx, dv_dx]).T



xAxis = np.linspace(0,100,10000)
print(shootingTwo(Gradientequation,xAxis,[10,None],[None,50]))


xAxis=np.linspace(0,100,10000)
solution=leapfrog(Gradientequation,xAxis, [10,10])
solution_2=eulerMethod(Gradientequation,xAxis, [10,10])
solution_3=AB(Gradientequation, xAxis,[10,10],2)
solution_4=predictorCorrector(Gradientequation,xAxis,[10,10])
solution_5= runegeKuttaSecond(Gradientequation,xAxis, [10,10], 0.5)
solution_6 = runegeKuttaFourth(Gradientequation,xAxis, [10,10])
plt.plot(xAxis,solution_6[:,1])
plt.plot(xAxis,solution_5[:,1])
plt.plot(xAxis, solution_4[:,1])
plt.plot(xAxis,solution_2[:,1])
plt.plot(xAxis,solution_3[:,1])
plt.plot(xAxis,solution[:,1])
plt.legend()
plt.show()
