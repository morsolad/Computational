import numpy as np
import matplotlib.pyplot as plt

#explicit euler method
#only for the diffusino equation as these equatino use central differnce plugged into it
#assume if no boundary conditions give then it is consant boundary contitions 
#initnal conditoins takes a array of [,]
#only 2d
def ParabolicDiffusionFixedBC(spaceArray, timeStep=1e-10,spaceStep=1e-10, endTime=10,D=10, initalConditions=None):

    d=D*(timeStep/spaceStep**2)

    for i in range(0,int(endTime/timeStep)):
        nextTimeStep=np.zeros(len(spaceArray)) #This has to be inside the loop to avoid pointing to space array the overwiteing tspace array when doing calcutions
            #arrays dont copy they point 

        #setting up vectorised gradient caluations
        leftPoint = spaceArray[:-2]
        rightPoint = spaceArray[2:]

        #calculating the next time step
        nextTimeStep[1:-1] = spaceArray[1:-1]+d*(leftPoint-2*spaceArray[1:-1]+rightPoint)


         #fixing the BC
        if initalConditions is not None:
            nextTimeStep[0] = d*((spaceArray[1]-2*spaceStep*initalConditions[0])-2*spaceArray[0]+spaceArray[1])+spaceArray[0]
            nextTimeStep[-1] = d*((spaceArray[-2]+2*spaceStep*initalConditions[-1])-2*spaceArray[-1]+spaceArray[-2])+spaceArray[-1]   
        else:
            nextTimeStep[0] = spaceArray[0]
            nextTimeStep[-1] = spaceArray[-1]

        spaceArray = nextTimeStep
    return spaceArray





# 1. Spatial parameters
D = 1.0
dx = 1 / 40.0         # h = 1/40
nx = int(1 / dx) + 1  # 41 points to cover 0 to 1
x = np.linspace(0, 1, nx)

# 2. Time parameters derived from d = 0.25
d = 0.25
dt = d * (dx**2) / D  

# Increased end time so the wave reaches the boundaries
endTime = 0.03

# 3. Initial Gaussian distribution (centered, away from boundaries)
u_initial = np.exp(-100 * (x - 0.5)**2)

# 4. Run simulations
# Test A: Fixed Value (Dirichlet) - Boundaries stay pinned at 0
u_dirichlet = ParabolicDiffusionFixedBC(u_initial, dt, dx, endTime, D, initalConditions=None)

# Test B: Fixed Derivative (Neumann) - Insulated boundaries (slope = 0)
u_neumann = ParabolicDiffusionFixedBC(u_initial, dt, dx, endTime, D, initalConditions=[0.0, 0.0])

# 5. Plotting to compare
plt.figure(figsize=(8, 5))

plt.plot(x, u_initial, color='black', linestyle='--', label='Initial (t=0)')
plt.plot(x, u_dirichlet, color='blue', linestyle='-', label=f'Fixed Value BCs (t={endTime})')
plt.plot(x, u_neumann, color='red', linestyle='-', label=f'Fixed Derivative BCs (t={endTime})')

plt.title(f"Explicit Diffusion (D={D}, h=1/40, d={d})\nComparing Boundary Conditions", fontsize=11)
plt.xlabel('x', fontsize=12)
plt.ylabel('u(x)', fontsize=12)
plt.xlim(0, 1)
plt.ylim(0, 1.05)
plt.grid(True, linestyle=':')
plt.legend()

plt.tight_layout()
plt.show()