import numpy as np
import matplotlib.pyplot as plt

#ODE method that estimaes the next point in your equation using the gradient equation/data 
#gradient method needs to be know analytically
#starting and end points are in index number
#reutrns current point plus all wanted predicted points after
def eulerMethod(xAxis,initalValue, startingPoint=0, endingPoint= None):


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
        gradientValue = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm

    return solution
#when we just have a set of data for the gradient we are just doing normal integration ie dx/dt=f(t) its only f(t) as thats when we take the data we cant chnage 2 varibles at once!

#instability caused by leafrogging over data points worse than lagrange polynomials
def leapfrog(xAxis,initalValue):
    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    stepSize=xAxis[1:]-xAxis[:-1]
    leap=1
    #generating the first point via eulers method
    solution[0:leap+1]=eulerMethod(xAxis,initalValue,0,leap+1)

    #iterating through the data 
    for i in range(leap, size-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValue = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i-1] + 2*gradientValue*stepSize[i]
        solution[i+1]=iterativeTerm
    return solution


#so far for constant step size only and so far for only order 2 ,4 as the weight change otherwise 
#instability caused by lagrange polynomaical weighting
def AB(xAxis, initalValue, order):

    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    gradientList=np.zeros([size,numVaribles])


    stepSize=xAxis[1:]-xAxis[:-1]
    leap=order-1
    #generating the first point via eulers method
    solution[0:leap+1]=eulerMethod(xAxis,initalValue,0,leap+1)
    print(solution[0:leap+1])
    print(Gradientequation(xAxis[0:leap+1],solution[0:leap+1])
)
    gradientList[0:leap+1]=Gradientequation(xAxis[0:leap+1,np.newaxis],solution[0:leap+1]) # have to use use axis as otherise doing matrix multiplciation


    #iterating through the data 
    for i in range(leap, size-1):
        #calculating the gradient at the current point you at 
            #have todo this as your y soliution might not be a staright line (ie you have to interate forward though the equation to get your next y to use in the gradient equation) 
        gradientValues = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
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

def predictorCorrector(xAxis,initalValue):

    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size,numVaribles])
    solution[0]=initalValue
    stepSize=xAxis[1:]-xAxis[:-1]

    #iterating through the data 
    for i in range(0, size-1):
        #prediction using euler method
        gradientPredict = Gradientequation(xAxis[i],solution[i]) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + gradientPredict*stepSize[i]

        gradientCorrect = Gradientequation(xAxis[i+1],iterativeTerm) # This might need to be chnaged depending on the equation were solving
        iterativeTerm = solution[i] + 1/2*(gradientCorrect+gradientPredict)*stepSize[i]
        solution[i+1]=iterativeTerm
    return solution
#when we just have a set of data for the gradient we are just doing normal integration ie dx/dt=f(t) its only f(t) as thats when we take the data we cant chnage 2 varibles at once!


#explicit single step method, at the moment 2nd order only 
def runegeKuttaSecond(xAxis, initalValue, alpha):

    size=len(xAxis)
    numVaribles = len(initalValue)
    solution=np.zeros([size, numVaribles])
    solution[0]=initalValue

    stepsize=xAxis[1:]-xAxis[:-1]

    for i in range(0, size-1):
        graidentA= Gradientequation(xAxis[i],solution[i])

        predictor = solution[i]+graidentA*stepsize[i]*alpha

        gradientB = Gradientequation(xAxis[i]+alpha*stepsize[i],predictor)

        solution[i+1] = solution[i]+ (1/(2*alpha))*((2*alpha-1)*graidentA+gradientB)*stepsize[i]
    return solution


def runegeKuttaFourth(xAxis, initalValue): #works for multivairble inital value needs to be a list

    size=len(xAxis)
    numVaribles=len(initalValue)
    solution=np.zeros([size,numVaribles])
    solution[0]=initalValue
    stepsize=xAxis[1:]-xAxis[:-1]

    for i in range(0, size-1):
        graidentA= Gradientequation(xAxis[i],solution[i])

        predictor = solution[i]+graidentA*stepsize[i]*0.5
        gradientB = Gradientequation(xAxis[i]+0.5*stepsize[i],predictor)

        corrector = solution[i]+gradientB*stepsize[i]*0.5
        gradientC = Gradientequation(xAxis[i]+0.5*stepsize[i],corrector)

        estimatedNextPoint = solution[i]+gradientC*stepsize[i]
        gradientD = Gradientequation(xAxis[i+1],estimatedNextPoint)

        solution[i+1] = solution[i]+ (1/6)*(graidentA+2*gradientB+2*gradientC+gradientD)*stepsize[i]
    return solution


def Gradientequation(xValue,yValue): #for multivarible yValue is a array of all the current values of the ODE varibles
                                    # so you need to split them up according and alsoreutn the list in the right order again
    return yValue*np.cos(xValue)


xAxis=np.linspace(0,20,2000)
solution=leapfrog(xAxis, [10])
solution_2=eulerMethod(xAxis, [10])
solution_3=AB(xAxis,[10],2)
solution_4=predictorCorrector(xAxis,[10])
solution_5= runegeKuttaSecond(xAxis, [10], 0.5)
solution_6 = runegeKuttaFourth(xAxis, [10])
plt.plot(xAxis,solution_6)
plt.plot(xAxis,solution_5)
plt.plot(xAxis, solution_4)
plt.plot(xAxis,solution_2)
plt.plot(xAxis,solution_3)
plt.plot(xAxis,solution)
plt.show()


#these so far are only for 1 variable where all initval values are at the same time t 



def shooting(xAxis,intValues):
    #so we guess the satrting condition to try reach our know condition
    #we map the denepdnace of the ending poisitinos we find at the final time we are looking for ie v_end(v_0)
    #we use this to root find something

    #pick a random strat poiny
    #intergrate forward to your time you want 
    #use rooting finding alrogigm
    #repeat
    #using secant so need to points to start

    initalPoint=np.random.rand(1,100,)


