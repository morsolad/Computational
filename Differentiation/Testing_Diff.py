import numpy as np
import Diff as df

xAxis=np.linspace(0,10,10)
data=np.array([1,2,3,4,5,6,67,21,3,12])
print(df.forwardDifferenceVectorized(xAxis, data))
print(df.backwardsDifferenceVectorized(xAxis, data))
print(df.centralDifferenceVectorized(xAxis,data))

