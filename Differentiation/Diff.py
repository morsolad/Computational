import numpy as np
#function that calculates the backwards differnce scheme
def backwards_vector(stepsize,data):
    left_side = data[1:]
    right_side = data[:-1]
    diff=(left_side-right_side)/stepsize
    result=np.append([0],diff)
    return result

def forwards_vector(stepsize,data):
    left_side = data[1:]
    right_side = data[:-1]
    diff=(left_side-right_side)/stepsize
    return np.append(diff,0)

def Central_difference_vectorized(stepsize,data):

    central = (backwards_vector(data,stepsize)+forwards_vector(data,stepsize))/2
    return central

step_size=10
data=np.array([1,2,3,4,5,6,67,21,3,12])
print(forwards_vector(step_size, data))
print(backwards_vector(step_size, data))
print(Central_difference_vectorized(step_size,data))


