import sys
import os

# Adds the parent directory to the system path
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
import Interpolation.Methods as md

from scipy.integrate import cumulative_trapezoid
import numpy as np
import scipy
import matplotlib.pyplot as plt

def congruential_gen(a,c,m,N):
    #Using 4 seeds to speed up appraoch using leapfrogging and vectorization
    number_list=np.array([1561,21154,3315161,447984203])
    new_numbers=number_list
    for i in range(1,N):
        new_numbers= (a*new_numbers+c)%m
        number_list = np.append(number_list, new_numbers)
    return number_list

#rejection moethod that interpolates instead of taking the nearest data value for more accurate results
def Rejection(f,x_axis,N):
    bounds=[min(x_axis),max(x_axis)]
    accepted_samples=np.array([])
    max_func=np.max(f)+1e-5
    while N>0:
        random_x = np.random.uniform(bounds[0], bounds[1], N)
        random_y = np.random.uniform(0, max_func, N)

        random_x_prob=md.spline(f,x_axis,random_x)

        mask = random_x_prob>random_y

        accepted_x = random_x[mask]

        if len(accepted_x) > 0:
            accepted_samples = np.append(accepted_samples,accepted_x)
            N -= len(accepted_x)

    return accepted_samples


def Transformation(f,x_axis,N):

    random_p = np.random.uniform(0,1,N)

    step_size=x_axis[1]-x_axis[0]
    #to avoid any completly 0 CDF values that arent the start
    f_safe = f + 1e-5
    cdf=np.append(np.array([0]),(cumulative_trapezoid(f_safe)*step_size))
    #normalining 
    cdf=cdf/cdf[-1]
    values = md.spline(x_axis, cdf, random_p)

    return values
    #need to intergarte our PDF 
    #then need to solve algebratic equation

    #Might want to add other control functions after ive finished transformation method


x_axis=np.linspace(0,10,50)
y_axis=np.linspace(0,10,50)

#could gernerlise this by splitting up shapes into seperate shape masks, using importance smapling making points ith a different distrbution and creating a PDF to use in importnace smapling calculations
def Monte_circle_int(radius,N):

    random_x = np.random.uniform(0,radius*2,N)
    random_y = np.random.uniform(0,radius*2,N)

    mask=(random_x-radius)**2+(random_y-radius)**2<radius**2

    accepted_x=random_x[mask]
    accepted_y=random_y[mask]

    prob=len(accepted_x)/len(random_x)
    volume=prob*(radius*2)**2
    sigma=np.sqrt(prob*(1-prob)/len(random_x))
    return volume, sigma

#vol, sig=Monte_circle_int(1,10)
#print(vol, sig)



def metropolis_thermo_shm(x_axis,temp):
    #here x axis represents the position of the particle in x

    #creating the starting position
    random=np.random.uniform(x_axis[0],x_axis[-1])
    cumsum=0


    Energy=0.5*30*(x_axis-1e-11)**2
    partition=np.trapezoid(np.exp(-Energy/(temp* scipy.constants.Boltzmann)),x_axis)
    PDF=np.exp(-Energy/(temp* scipy.constants.Boltzmann))/partition


    for i in range(0,500):
        #creating my random walk step
        x_step=random+np.random.uniform(-1e-12,1e-12)

        #calculting my random points walks
        E_random=0.5*30*(random-1e-11)**2
        E_step=0.5*30*(x_step-1e-11)**2

        P_random=np.exp(-E_random/(temp* scipy.constants.Boltzmann))/partition
        p_step=np.exp(-E_step/(temp* scipy.constants.Boltzmann))/partition

        if p_step>=P_random:
            random=x_step
        else:
            p_acc=p_step/P_random
            check=np.random.uniform(0,1)
            if p_acc>check:
                random=x_step

    for i in range(0,10000):
        #creating my random walk step
        x_step=random+np.random.uniform(-1e-12,1e-12)

        #calculting my random points walks
        E_random=0.5*30*(random-1e-11)**2
        E_step=0.5*30*(x_step-1e-11)**2

        P_random=np.exp(-E_random/(temp* scipy.constants.Boltzmann))/partition
        p_step=np.exp(-E_step/(temp* scipy.constants.Boltzmann))/partition

        if p_step>=P_random:
            random=x_step
        else:
            p_acc=p_step/P_random
            check=np.random.uniform(0,1)
            if p_acc>check:
                random=x_step

        cumsum+=random

    plt.plot(x_axis,PDF)
    plt.show()
    #need to select a sample poit?


    #seek the maxium of the PDF 
        #IF the density of these points mateches the size of P ie like before then the average value of Q at these pints is the weighted integral of Q and the PDF

    return cumsum/10000

x_axis=np.linspace(0,2e-11,100)
print(metropolis_thermo_shm(x_axis,20))

