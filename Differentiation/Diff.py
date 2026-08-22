import numpy as np

#function that calculates the backwards differnce scheme for constant step size at second order accuracy
def backwardsDifferenceVectorized(x_axis,data):
    stepSize=(x_axis[1:]-x_axis[:-1])[0]

    #setting up and doing vectorized calculations
    left_side = data[1:]
    right_side = data[:-1]
    diff=(left_side-right_side)/stepSize

    #attaching the first data point as there is no gradient for the starting index
    return np.append([0],diff)


#function that calculates the forwards differnce scheme for constant step size at second order accuracy

def forwardDifferenceVectorized(x_axis,data):
    stepSize=(x_axis[1:]-x_axis[:-1])[0]

    #setting up and doing vectorized calculations
    left_side = data[1:]
    right_side = data[:-1]
    diff=(left_side-right_side)/stepSize

    #attaching the last data point as there is no gradient for the starting index
    return np.append(diff,0)


#function that calculates the central differnce scheme for constant step size at second order accuracy
def centralDifferenceVectorized(x_axis,data):
    #calculating the central difference
    return (backwardsDifferenceVectorized(x_axis,data)+forwardDifferenceVectorized(x_axis,data))/2
