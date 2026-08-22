
import sys
import os

# Adds the parent directory to the system path
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import Differentiation.Diff as df
import numpy as np

def Gradient_method(x_axis,data):

    step_size=(x_axis[1]-x_axis[0])
    Gradient=df.Central_difference_vectorized(step_size,data)

    start = np.random(0,len(data))

    for i in range(0,100):
        
